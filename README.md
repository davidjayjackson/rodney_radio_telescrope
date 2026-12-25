# Rodney's Radio Telescope

Old C++ code for a 4-channel radio telescope, to be converted to Python.
This README explains what the original source file, `ELF_FFT.CPP`, does.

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

## Bugs to avoid copying into Python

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

## Converting it to Python

Most of this file reduces to `numpy.fft.rfft`, some array arithmetic and
`matplotlib`. However, `numpy` will give slightly different results from the
original because it doesn't have the FFT bug.

Rodney suggested setting the missing `.h` parameters to zero, but that won't work
for all of them. The **sample rate** and the **`div0`/`div1` divisors** are used
in division, so they need real values. The code that reads the data and fills in
those values isn't in this file.

Still needed from Rodney:

- a sample data file
- the sample rate
- any other `.CPP` files from RadScope
