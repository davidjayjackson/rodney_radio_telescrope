"""RadScope ELF FFT analysis: a Python conversion of ELF_FFT.CPP.

The numerical work and the CSV report follow the C++. The Borland OWL window is
replaced by a command line and a matplotlib figure with the same six graphs.

Deliberate differences from the C++:

* The FFT twiddle-factor bug is fixed. Pass ``legacy=True`` to reproduce it,
  for example to compare against reports saved by the original program.
* Channel 3 no longer depends on channel 2 being present.
* Average intensities (``cumN / divN`` in the C++) are passed in directly,
  because the code that computed them was in another source file. For RadScope
  files they default to the mean of the samples used.
"""

import argparse
import math
import sys
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

NUM_CHANNELS = 4
SMALL = 1e-10  # ctov() treats real/imaginary parts below this as zero


@dataclass
class Spectrum:
    """The lower half of a spectrum: 0 Hz to half the sample rate, inclusive."""

    freq: np.ndarray  # Hz
    values: np.ndarray  # complex, normalized so an input channel's mean mag is 1
    mag: np.ndarray
    angle: np.ndarray  # radians; can exceed +/-pi because squaring doubles it

    @property
    def bin_width(self) -> float:
        return float(self.freq[1])


@dataclass
class Analysis:
    channels: dict[int, Spectrum]
    intensities: dict[int, float]  # average intensity of each channel, in Jy
    cross: Spectrum | None = None
    total: Spectrum | None = None

    @property
    def mean_intensity(self) -> float:
        return sum(self.intensities.values()) / len(self.intensities)


def calfft(samples: Sequence[float] | np.ndarray, legacy: bool = False) -> np.ndarray:
    """Scale samples to a peak of 1 and return their full complex FFT.

    Only the first 2**m samples are used, for the largest m that fits.
    """
    data = np.asarray(samples, dtype=float)
    if data.ndim != 1 or data.size < 2:
        raise ValueError("need a one-dimensional series of at least 2 samples")
    data = data[: 2 ** (data.size.bit_length() - 1)]
    if not np.isfinite(data).all():
        raise ValueError("samples contain missing or non-finite values")
    peak = np.abs(data).max()
    if peak == 0:
        raise ValueError("all samples are zero")
    data = data / peak
    return _legacy_fft(data) if legacy else np.fft.fft(data)


def _legacy_fft(data: np.ndarray) -> np.ndarray:
    """The radix-2 FFT exactly as written in the C++, including its bug."""
    n = data.size
    stages = n.bit_length() - 1
    order = [int(format(i, f"0{stages}b")[::-1], 2) for i in range(n)]
    a = data[order].astype(complex)
    for stage in range(1, stages + 1):
        step = 2**stage
        half = step // 2
        u_real, u_imag = 1.0, 0.0
        w_real, w_imag = math.cos(math.pi / half), -math.sin(math.pi / half)
        for j in range(half):
            upper = a[j::step].copy()
            product = a[j + half :: step] * complex(u_real, u_imag)
            a[j::step] = upper + product
            a[j + half :: step] = upper - product
            u_real = u_real * w_real - u_imag * w_imag
            # The bug: this should use the value u_real had before the line above.
            u_imag = u_real * w_imag + u_imag * w_real
    return a


def _to_polar(values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """ctov(): magnitude and angle, with tiny components treated as zero."""
    real = np.where(np.abs(values.real) < SMALL, 0.0, values.real)
    imag = np.where(np.abs(values.imag) < SMALL, 0.0, values.imag)
    return np.hypot(real, imag), np.arctan2(imag, real)


def channel_spectrum(
    samples: Sequence[float] | np.ndarray, sample_rate: float, legacy: bool = False
) -> Spectrum:
    """Squared (power) spectrum of one channel, normalized to a mean of 1."""
    if not (math.isfinite(sample_rate) and sample_rate > 0):
        raise ValueError("sample rate must be a positive number")
    full = calfft(samples, legacy)
    n = full.size
    mag, angle = _to_polar(full[: n // 2 + 1])
    # Squaring a complex number squares its magnitude and doubles its angle.
    mag = mag**2
    angle = angle * 2
    mag = mag / mag.mean()
    freq = np.arange(n // 2 + 1) * sample_rate / n
    return Spectrum(freq, mag * np.exp(1j * angle), mag, angle)


def quad_cross(spectra: Sequence[Spectrum]) -> Spectrum:
    """Geometric mean of the magnitudes, with the average of the angles."""
    # Taking roots before multiplying avoids overflow.
    mag = np.prod([s.mag ** (1 / len(spectra)) for s in spectra], axis=0)
    angle = np.mean([s.angle for s in spectra], axis=0)
    return Spectrum(spectra[0].freq, mag * np.exp(1j * angle), mag, angle)


def quad_sum(spectra: Sequence[Spectrum]) -> Spectrum:
    """Average of the complex spectra."""
    values = np.mean([s.values for s in spectra], axis=0)
    return Spectrum(spectra[0].freq, values, *_to_polar(values))


def analyze(
    channels: Mapping[int, Sequence[float] | np.ndarray],
    sample_rate: float,
    intensities: Mapping[int, float] | None = None,
    legacy: bool = False,
) -> Analysis:
    """Analyze up to four channels, adding cross and sum if all are present.

    A channel without an intensity gets 1.0, so its output is relative, not Jy.
    """
    if not channels:
        raise ValueError("no channel data")
    if not set(channels) <= set(range(NUM_CHANNELS)):
        raise ValueError("channel numbers must be 0 to 3")
    spectra = {}
    for ch in sorted(channels):
        try:
            spectra[ch] = channel_spectrum(channels[ch], sample_rate, legacy)
        except ValueError as err:
            raise ValueError(f"channel {ch}: {err}") from err
    given = intensities or {}
    result = Analysis(spectra, {ch: float(given.get(ch, 1.0)) for ch in spectra})
    if len(spectra) == NUM_CHANNELS:
        ordered = list(spectra.values())
        if len({s.freq.size for s in ordered}) != 1:
            raise ValueError("all four channels must have the same FFT length")
        result.cross = quad_cross(ordered)
        result.total = quad_sum(ordered)
    return result


def _rows(spectrum: Spectrum, intensity: float) -> list[str]:
    # Average Jy can be negative (below the calibrated floor); power cannot.
    scale = abs(intensity) / spectrum.bin_width
    # The C++ always used 1 decimal, too few for RadScope files' slow sampling.
    width = spectrum.bin_width
    places = 1 if width >= 0.1 else 2 - math.floor(math.log10(width))
    return [
        f"{f:.{places}f},{v.real * scale:g},{v.imag * scale:g},{m * scale:g},{a:g}"
        for f, v, m, a in zip(
            spectrum.freq, spectrum.values, spectrum.mag, spectrum.angle
        )
    ]


def format_report(
    analysis: Analysis,
    source: str = "",
    ref_min: float = 0.0,
    header: Sequence[str] = (),
) -> str:
    """The CSV text the C++ program put in its edit window."""
    averages = [
        f"{analysis.intensities[ch]:.0f}" if ch in analysis.intensities else ""
        for ch in range(NUM_CHANNELS)
    ]
    lines = [
        "ELF FFT Results",
        f"Source File : ,{source}",
        *header,
        "RefMin,Int Jy(0),Int Jy(1),Int Jy(2),Int Jy(3)",
        ",".join([f"{ref_min:.3f}", *averages]),
    ]
    for ch, spectrum in analysis.channels.items():
        lines.append(f"CH{ch} FREQ,REAL,IMAG,MAG,ANGLE")
        lines += _rows(spectrum, analysis.intensities[ch])
        lines.append(f"END CH{ch} DATA")
    for name, spectrum in (("CROSS", analysis.cross), ("SUM", analysis.total)):
        if spectrum is not None:
            lines += [f"QUAD {name} DATA", "FREQ,REAL,IMAG,MAG,ANGLE"]
            lines += _rows(spectrum, analysis.mean_intensity)
            lines.append(f"END QUAD {name} DATA")
    return "\n".join(lines) + "\n"


def plot(analysis: Analysis, title: str = "", above: Sequence[int] = ()):
    """Draw the original window's graphs and return the matplotlib figure.

    ``above`` lists channels whose carrier is above the signal; as in the C++,
    this only adds "INV" to the titles.
    """
    from matplotlib.figure import Figure

    get = analysis.channels.get
    # (title, spectrum, channel whose carrier setting decides "INV")
    panels = [
        ("Ch0", get(0), 0), ("Ch1", get(1), 1), ("4 X", analysis.cross, 1),
        ("Ch2", get(2), 2), ("Ch3", get(3), 3), ("4 +", analysis.total, 3),
    ]  # fmt: skip
    figure = Figure(figsize=(12, 7), layout="constrained")
    figure.suptitle(f"RadScope ELF FFT File: {title}")
    for axes, (name, spectrum, ch) in zip(figure.subplots(2, 3).flat, panels):
        if spectrum is None:
            axes.set_axis_off()
            continue
        peak = spectrum.mag.max()
        axes.vlines(
            spectrum.freq, 0, spectrum.mag / (peak or 1), color="green", linewidth=1
        )
        axes.set_title(f"{name} INV" if ch in above else name)
        axes.set_xlim(0, spectrum.freq[-1])
        axes.set_ylim(0, 1.05)
        axes.set_xlabel("Hz")
        axes.set_ylabel("Normalized")
    return figure


@dataclass
class Recording:
    """The contents of a RadScope Time Domain Data file."""

    channels: dict[int, np.ndarray]  # Jy
    minutes: np.ndarray
    header: list[str]  # the lines RadScope copied into its reports

    @property
    def _steps(self) -> np.ndarray:
        return np.diff(self.minutes)

    @property
    def sample_rate(self) -> float:
        """Rows per second, ignoring pauses."""
        steps = self._steps
        return 1 / (60 * float(steps[steps < 1.5 * np.median(steps)].mean()))

    def gaps(self, rows: int) -> list[float]:
        """Minutes at which recording paused within the first ``rows`` rows."""
        steps = self._steps[: rows - 1]
        return self.minutes[:-1][: rows - 1][
            steps >= 1.5 * np.median(self._steps)
        ].tolist()


def is_radscope(path: str | Path) -> bool:
    with open(path, encoding="latin-1") as file:
        return file.readline().startswith("RadScope Time Domain Data")


def read_radscope(path: str | Path, column: str = "Snap") -> Recording:
    """Read a RadScope file, using its "Snap" or "Int" (integrated) columns."""
    lines = Path(path).read_text(encoding="latin-1").splitlines()
    start = next((i for i, s in enumerate(lines) if s.startswith("Min,")), None)
    if start is None:
        raise ValueError(f"{path}: no line of column names starting with Min")
    names = [name.strip() for name in lines[start].split(",")]
    wanted = {
        ch: names.index(f"{column}{ch}Jy")
        for ch in range(NUM_CHANNELS)
        if f"{column}{ch}Jy" in names
    }
    if not wanted:
        raise ValueError(f"{path}: no {column} columns")
    rows = []
    for number, line in enumerate(lines[start + 1 :], start + 2):
        fields = line.split(",")
        if len(fields) == 1:  # blank, or a marker such as "Pause"
            continue
        try:
            rows.append([float(fields[i]) for i in (0, *wanted.values())])
        except (ValueError, IndexError):
            raise ValueError(f"{path}: cannot read line {number}: {line}") from None
    if len(rows) < 2:
        raise ValueError(f"{path}: need at least 2 rows of data")
    table = np.array(rows)
    if not (np.diff(table[:, 0]) > 0).all():
        raise ValueError(f"{path}: the Min column must always increase")
    lmst = next((i for i, s in enumerate(lines[:start]) if "LMST" in s.upper()), -1)
    return Recording(
        {ch: table[:, i] for i, ch in enumerate(wanted, 1)},
        table[:, 0],
        lines[1 : lmst + 1],
    )


def read_channels(path: str | Path) -> dict[int, np.ndarray]:
    """Read samples from a CSV with any of the columns ch0, ch1, ch2, ch3."""
    table = pd.read_csv(path, comment="#", skipinitialspace=True)
    table.columns = [str(c).strip().lower() for c in table.columns]
    channels = {}
    for ch in range(NUM_CHANNELS):
        if f"ch{ch}" in table:
            column = pd.to_numeric(table[f"ch{ch}"]).to_numpy(dtype=float)
            if not np.isnan(column).all():
                channels[ch] = column
    if not channels:
        raise ValueError(f"{path}: no data in columns named ch0, ch1, ch2 or ch3")
    return channels


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="rodney-radio-telescrope",
        description="Compute RadScope ELF FFT spectra from sampled channel data.",
    )
    parser.add_argument(
        "input", type=Path, help="RadScope file, or CSV with columns ch0 to ch3"
    )
    parser.add_argument(
        "-r", "--sample-rate", type=float,
        help="samples per second (default for RadScope files: from the Min column)",
    )  # fmt: skip
    parser.add_argument(
        "--column", choices=["Snap", "Int"], default="Snap",
        help="RadScope columns to use: Snap (default) or Int, the integrated ones",
    )  # fmt: skip
    parser.add_argument(
        "--jy", type=float, nargs=4, metavar=("J0", "J1", "J2", "J3"),
        help="average intensity of each channel in Jy (default: the data's "
        "mean for RadScope files, otherwise 1, giving relative units)",
    )  # fmt: skip
    parser.add_argument(
        "--ref-min", type=float,
        help="RefMin value (default: a RadScope file's first Min, otherwise 0)",
    )  # fmt: skip
    parser.add_argument(
        "--above", type=int, nargs="*", default=[], choices=range(NUM_CHANNELS),
        help="channels whose carrier is above the signal (labels graphs INV)",
    )  # fmt: skip
    parser.add_argument(
        "--legacy", action="store_true", help="reproduce the original FFT bug"
    )
    parser.add_argument(
        "-o", "--output", type=Path, help="report file (default: INPUT_ELF_FFT.csv)"
    )
    parser.add_argument("--plot", type=Path, help="save graphs here, e.g. out.png")
    args = parser.parse_args(argv)

    output = args.output or args.input.with_name(f"{args.input.stem}_ELF_FFT.csv")
    try:
        for target in (output, args.plot):
            if target is not None and target.resolve() == args.input.resolve():
                raise ValueError("an output file would overwrite the input file")
        rate, ref_min, header = args.sample_rate, args.ref_min, []
        intensities = dict(enumerate(args.jy)) if args.jy else None
        if is_radscope(args.input):
            recording = read_radscope(args.input, args.column)
            channels, header = recording.channels, recording.header
            total = recording.minutes.size
            used = 2 ** (total.bit_length() - 1)  # as calfft() does
            if rate is None:
                rate = recording.sample_rate
            if ref_min is None:
                ref_min = float(recording.minutes[0])
            if intensities is None:
                intensities = {ch: d[:used].mean() for ch, d in channels.items()}
            print(f"Using the first {used} of {total} rows, {rate:.4g} per second")
            for minute in recording.gaps(used):
                print(
                    f"warning: recording paused at minute {minute:g}; "
                    "the FFT treats the data as continuous",
                    file=sys.stderr,
                )
        else:
            if rate is None:
                raise ValueError("--sample-rate is required for this file")
            channels = read_channels(args.input)
        analysis = analyze(channels, rate, intensities, args.legacy)
        output.write_text(
            format_report(analysis, args.input.name, ref_min or 0.0, header)
        )
        print(f"Wrote {output}")
        if args.plot:
            plot(analysis, args.input.name, args.above).savefig(args.plot, dpi=120)
            print(f"Wrote {args.plot}")
    except (OSError, ValueError) as err:
        print(f"error: {err}", file=sys.stderr)
        return 1
    return 0
