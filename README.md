# Rodney's Radio Telescope

Old C++ code for a 4-channel radio telescope, converted to Python.
This README explains what the original source file, `ELF_FFT.CPP`, does, and how
to use the Python version.

**Status:** the conversion works on made-up signals, but hasn't been run on real
telescope data yet. See [What we need from Rodney](#what-we-need-from-rodney).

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
uv run rodney-radio-telescrope samples.csv --sample-rate 1024 --plot graphs.png
```

The input is a CSV with a header row and any of the columns `ch0`, `ch1`, `ch2`
and `ch3`, one sample per row. This layout is a placeholder until we have one of
Rodney's data files.

| Option | Meaning |
|---|---|
| `--sample-rate` | Samples per second (required) |
| `--jy J0 J1 J2 J3` | Average intensity of each channel in Jy. Without it, results are relative, not Jy |
| `--ref-min` | The RefMin value written in the report |
| `--above 0 2` | Channels whose carrier is above the signal; labels their graphs "INV" |
| `--legacy` | Reproduce the original FFT bug, to compare with old reports |
| `-o`, `--plot` | Where to write the report and the graphs |

Run the tests with `uv run pytest`.

### What's different from the C++

- **Bugs fixed:** the FFT error is gone, and channel 3 no longer needs channel 2.
  Results will therefore differ from old reports unless you use `--legacy`.
- **Left out:** the editable text window, and copying the source file's header
  lines (up to the "LMST" line) into the report, because we don't have an example
  of that format.

### How it was checked

- **Against the original:** Rodney's own FFT code was compiled, and both versions
  were run on the same random data. With `--legacy`, they match to rounding error.
- **Automated tests:** all 13 pass.
- **Made-up signals:** all four channels were given a shared 100 Hz tone plus a
  different tone each. The "4 X" graph kept only the shared tone, as it should.

The rest of the calculations (power, Jy scaling, cross and sum) were converted by
reading the code. The tests cover them, but they haven't been compared with the
original program's output.

## What we need from Rodney

- **A sample data file:** the input format above is a guess.
- **The real sample rate:** the 1024 above is only an example. It can't be set to
  zero like other missing `.h` parameters, because the calculations depend on it.
- **Average intensity per channel, in Jy:** the original calculated these
  (`cum0/div0` and so on) in a source file we don't have. Pass them with `--jy`.
- **An old RadScope report and its input data:** these would let us check the
  whole conversion.
- **Any other RadScope source files**, especially the code that reads the data.
