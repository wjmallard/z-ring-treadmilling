# z-ring-treadmilling

FtsZ treadmilling velocity from TIRF microscopy

## Overview

This pipeline measures FtsZ treadmilling velocities in live cells. It is designed for cells expressing fluorescently tagged FtsZ, imaged via TIRF time-lapse microscopy.

FtsZ filaments treadmill: subunits add at one end while leaving from the other. To measure the resulting rate of apparent filament motion, this pipeline tracks individual spots, extracts trajectories, identifies monotonic runs of directed motion, and calculates velocities from mean squared displacement (MSD) analysis.

**Note:** Fluorescent tags on FtsZ disrupt polymer function, likely affecting treadmilling dynamics. See Appendices B and E of the linked dissertation for discussion.

## Pipeline

The analysis proceeds through four stages:

0. **Detect and track spots** — Identify and track FtsZ spots using TrackMate (Fiji/Jython).
1. **Parse tracks** — Extract spot and track data from TrackMate XML output.
2. **Calculate velocities** — Find longest monotonic subsequences, fit MSD vs tau, extract velocities from quadratic fits.
3. **Plot distributions** — Aggregate velocities across movies and generate histograms.

## Dependencies

- Python 3.8+
- numpy
- pandas
- scipy
- matplotlib
- scikit-learn
- Fiji with TrackMate plugin (for step 0)

## Citation

Developed during doctoral research documented in:

> Mallard, W. (2025). *FtsZ phosphorylation modulates tail-core binding to tune cell division in Bacillus subtilis*. Doctoral dissertation, Harvard University.

## License

MIT License. See [LICENSE](LICENSE).
