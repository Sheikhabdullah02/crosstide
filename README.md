# Crosstide: co-channel and adjacent-channel interference in MATLAB

A MATLAB simulation of two radios getting in each other's way, on the same channel and on the next one.

![Received symbols on the same channel and next to it](constellations.png)

## What it found

Share of symbols read wrongly when the other radio shares the channel:

| My signal is stronger by | BPSK | QPSK | 16-QAM |
|---|---|---|---|
| 0 dB | 0% | 44.5% | |
| 2 dB | 0% | 2.0% | |
| 8 dB | 0% | 0% | 41.8% |
| 12 dB | 0% | 0% | 3.8% |
| 16 dB | 0% | 0% | 0.2% |

- **Faster signals break first.** 16-QAM carries four bits in each symbol, so its points sit closer together.
- **Moving one channel away fixes it.** With the other radio 1.5 symbol rates away, errors fell to 0.01% or less in every test.

![The same two signals by frequency](spectra.png)

## Run it

Open `crosstide.m` in MATLAB and press Run, or:

```bash
octave crosstide.m
```

It ends with a check of its own results. I ran it in GNU Octave.

## Limits

The other radio is always QPSK and perfectly in step with mine, which makes it easier than real interference. Fading and movement are left out.
