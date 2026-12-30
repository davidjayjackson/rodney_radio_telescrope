# Rodney's Radio Telescope

Old C++ code for a 4-channel radio telescope, converted to Python.
This README explains what the original source file, `ELF_FFT.CPP`, does, and how
to use the Python version.

**Status:** the program reads real RadScope files, but its results haven't been
compared with the original program's. See [What we need from Rodney](#what-we-need-from-rodney).

## Overview

`ELF_FFT.CPP` is the spectrum-analysis window of a larger Windows program called
RadScope. It takes sampled data from up to 4 radio telescope channels, runs a
Fast Fourier Transform (FFT) on each, and writes the spectra out as CSV text. It
also draws small bar graphs of them.

It looks like Borland C++ using the OWL GUI library, and much of its 1,536 lines
is window handling rather than science. The header it depends on, `RadScope.h`,
is missing.

## The three classes

| Class | Role |
|---|---|
| `ELF_FFT` | The maths: the FFT and its helper functions |
| `TELF_FFTEdit` | The text box holding the CSV results: cut/paste/undo and saving |
| `TELF_FFTMDIChild` | The window: runs the analysis, draws the graphs, handles closing and refreshing |

## The maths (`ELF_FFT`)

- **`calfft()`** is the FFT:
  1. It uses the largest power-of-2 number of samples available.
  2. It scales the data so the largest absolute value is 1. A smoothing
     (Hanning) step is commented out.
  3. It runs a standard radix-2 FFT.
- **`getith()`** finds the i-th sample by walking a linked list from the start,
  which is very slow for large inputs.
- **`ctov()`** converts real/imaginary values to magnitude/angle.
- **`compalloc()`** allocates the linked list. Nothing in this file ever frees it.

## The main process (`WriteLine0`)

1. Copies the source file's header lines and writes each channel's average
   intensity in janskys (Jy).
2. For each channel with data, it:
   - runs the FFT and keeps the lower half (0 Hz to half the sample rate)
   - squares each complex value, giving power and a doubled phase angle
   - divides by the mean power, then multiplies by the channel's average Jy and
     divides by the bin width, giving roughly Jy per Hz
   - writes `FREQ,REAL,IMAG,MAG,ANGLE` rows
3. If all four channels are present, it adds two combined spectra:
   - **Quad Cross:** the geometric mean of the four magnitudes, with the average
     of the angles. This highlights signals common to all channels.
   - **Quad Sum:** the average of the four complex spectra.

`Paint()` and `PlotGraph()` then draw up to six graphs: Ch0–Ch3, "4 X" (cross)
and "4 +" (sum). "INV" in a title means the carrier is set above the signal.

## Bugs in the original

- **The FFT is slightly wrong.** When updating the rotation factor, `calfft()`
  overwrites `ptru->real` and then uses the new value to calculate `ptru->imag`.
  This was reproduced in Python with pure test tones. The peak landed in the
  right bin, but power leaked into others: the peak held anywhere from 31% to
  nearly 100% of the power, when it should hold 100%. With the old value saved
  first, the result matched a true Fourier transform.
- **Channel 3 only runs if channel 2 has data.** A misplaced brace puts its code
  inside the `if(chan2)` block.
- **The above/below carrier setting doesn't change frequencies.** Both branches
  of `GetFreq()` do the same calculation, so it only affects graph titles.

## The Python version

The conversion is in `src/rodney_radio_telescrope/elf_fft.py`. It replaces the
Windows GUI with a command line, a CSV report and an image of the six graphs.

```
uv run rodney-radio-telescrope 070822sunscanCOTDM.csv --plot graphs.png
```

The input can be either:

- **A RadScope "Time Domain Data" file**, like the example above. The sample rate
  is worked out from the `Min` column.
- **A plain CSV** with a header row and any of the columns `ch0`, `ch1`, `ch2` and
  `ch3`, one sample per row. This needs `--sample-rate`.

With RadScope files, note that:

- **The spectra show slow changes only.** The file has one averaged reading about
  every 5 seconds, so they cover 0 to about 0.1 Hz. In a sun scan, the sun's slow
  rise and fall dominates. The original may have analyzed the fast raw samples
  instead, which aren't in this file.
- **Only the first power-of-2 rows are used**, as in the original: 1024 of the
  1389 in the example.
- **Pauses are not filled in.** The FFT treats the data as continuous, and the
  program prints a warning.

| Option | Meaning |
|---|---|
| `--sample-rate` | Samples per second. Required for a plain CSV |
| `--column` | RadScope columns to use: `Snap` (default) or `Int`, the integrated ones |
| `--jy J0 J1 J2 J3` | Average intensity of each channel in Jy. Without it, RadScope files use the mean of the data, and plain CSV results are relative, not Jy |
| `--ref-min` | The RefMin value written in the report |
| `--above 0 2` | Channels whose carrier is above the signal; labels their graphs "INV" |
| `--legacy` | Reproduce the original FFT bug, to compare with old reports |
| `-o`, `--plot` | Where to write the report and the graphs |

Run the tests with `uv run pytest`.

### What's different from the C++

- **Bugs fixed:** the FFT error is gone, and channel 3 no longer needs channel 2.
  Results will therefore differ from old reports unless you use `--legacy`.
- **Changed:** frequencies get more decimal places when the original's one isn't
  enough, and a negative average Jy no longer makes the power negative.
- **Left out:** the editable text window.

### How it was checked

- **Against the original:** Rodney's own FFT code was compiled, and both versions
  were run on the same random data. With `--legacy`, they match to rounding error.
- **Automated tests:** all 17 pass, including ones that read the real example file.
- **Made-up signals:** all four channels were given a shared 100 Hz tone plus a
  different tone each. The "4 X" graph kept only the shared tone, as it should.

The rest of the calculations (power, Jy scaling, cross and sum) were converted by
reading the code. The tests cover them, but they haven't been compared with the
original program's output.

## What we need from Rodney

- **What the FFT should analyze:** the slow Jy readings in the Time Domain file, or
  the fast raw samples? If the raw samples, we need an example file of those.
- **Which columns to use:** `Snap` or `Int`? We assumed `Snap`.
- **The old ELF FFT report** for `070822sunscanCOTDM.csv`, or any other report with
  its input data. This would let us check the whole conversion.
- **Any other RadScope source files**, especially the code that reads the data.
