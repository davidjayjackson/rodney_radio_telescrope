from pathlib import Path

import numpy as np
import pytest

from rodney_radio_telescrope.elf_fft import (
    analyze,
    calfft,
    format_report,
    main,
    plot,
    read_radscope,
)

RATE = 1024.0
REAL_FILE = Path(__file__).parents[1] / "070822sunscanCOTDM.csv"


def tone(bin_number, n=256):
    return np.cos(2 * np.pi * bin_number * np.arange(n) / n)


def test_uses_power_of_two_samples_and_scales_peak():
    data = 5 * tone(10, 300)
    np.testing.assert_allclose(calfft(data), np.fft.fft(data[:256] / 5), atol=1e-9)


def test_tone_frequency_and_normalization():
    s = analyze({0: tone(51)}, RATE).channels[0]
    assert s.freq[s.mag.argmax()] == 51 * RATE / 256
    assert s.freq[-1] == RATE / 2
    assert s.mag.mean() == pytest.approx(1)
    assert s.mag.max() == pytest.approx(s.mag.sum())


def test_legacy_leaks_power():
    s = analyze({0: tone(51)}, RATE, legacy=True).channels[0]
    assert s.mag.argmax() == 51
    assert s.mag.max() / s.mag.sum() == pytest.approx(0.311, abs=0.001)


def test_quad_of_identical_channels_equals_one_channel():
    data = np.random.default_rng(1).normal(size=128)
    a = analyze(dict.fromkeys(range(4), data), RATE)
    for combined in (a.cross, a.total):
        np.testing.assert_allclose(combined.values, a.channels[0].values, atol=1e-9)


def test_cross_only_keeps_common_signal():
    a = analyze({ch: tone(20) + tone(30 + ch) for ch in range(4)}, RATE)
    assert a.cross.mag.argmax() == 20
    assert a.cross.mag[30:34].max() < 1e-3 * a.cross.mag[20]


def test_channel_3_does_not_need_channel_2():
    a = analyze({3: tone(5)}, RATE)
    assert list(a.channels) == [3] and a.cross is None
    assert "END CH3 DATA" in format_report(a)


def test_report_scaling():
    report = format_report(analyze({0: tone(51)}, RATE, {0: 200.0})).splitlines()
    assert report[3] == "0.000,200,,,"
    # All power in one of 129 bins, times 200 Jy, over a 4 Hz bin width.
    assert float(report[5 + 51].split(",")[3]) == pytest.approx(129 * 200 / 4)


@pytest.mark.parametrize("data", [[], [1.0], [0.0] * 8, [1.0, np.nan]])
def test_bad_samples(data):
    with pytest.raises(ValueError, match="channel 0"):
        analyze({0: data}, RATE)


def test_plot_titles():
    a = analyze({ch: tone(9) for ch in range(4)}, RATE)
    titles = [ax.get_title() for ax in plot(a, above=[1]).axes]
    assert titles == ["Ch0", "Ch1 INV", "4 X INV", "Ch2", "Ch3", "4 +"]


def test_command_line(tmp_path):
    source = tmp_path / "in.csv"
    np.savetxt(source, np.column_stack([tone(7)] * 4), delimiter=",",
               header="ch0,ch1,ch2,ch3", comments="")  # fmt: skip
    png = tmp_path / "out.png"
    assert main([str(source), "-r", "1024", "--plot", str(png)]) == 0
    assert "END QUAD SUM DATA" in (tmp_path / "in_ELF_FFT.csv").read_text()
    assert png.stat().st_size > 0
    assert main([str(source), "-r", "0"]) == 1
    assert main([str(source), "-r", "1024", "-o", str(source)]) == 1


def test_read_real_radscope_file():
    r = read_radscope(REAL_FILE)
    assert [d.size for d in r.channels.values()] == [1389] * 4
    assert [d[0] for d in r.channels.values()] == [-9648, -3284, -11912, -5907]
    assert r.sample_rate == pytest.approx(1 / 5.12, rel=0.01)
    assert r.gaps(1024) == [60.013] and r.gaps(512) == []
    assert r.header[0].startswith("Created:") and r.header[-1].startswith("LMST")
    assert read_radscope(REAL_FILE, "Int").channels[0][1] == -7668


def test_command_line_with_radscope_file(tmp_path, capsys):
    out = tmp_path / "out.csv"
    assert main([str(REAL_FILE), "-o", str(out)]) == 0
    assert "paused at minute 60.013" in capsys.readouterr().err
    lines = out.read_text().splitlines()
    first = lines.index("CH0 FREQ,REAL,IMAG,MAG,ANGLE") + 1
    freqs = [float(s.split(",")[0]) for s in lines[first : first + 513]]
    assert len(set(freqs)) == 513
    assert lines[first - 2].startswith("0.090,")


def test_radscope_bad_row(tmp_path):
    bad = tmp_path / "bad.csv"
    bad.write_text("RadScope Time Domain Data\nMin,Snap0Jy\n0.1,5\n0.2,oops\n")
    with pytest.raises(ValueError, match="line 4"):
        read_radscope(bad)


def test_plain_csv_needs_sample_rate(tmp_path):
    source = tmp_path / "in.csv"
    source.write_text("ch0\n1\n2\n")
    assert main([str(source)]) == 1
