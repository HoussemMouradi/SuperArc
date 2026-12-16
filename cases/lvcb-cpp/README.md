# Standalone SuperArc reconstruction

This is a fresh reconstruction of the planar and half-volume switching arc solvers. Development checkpoints are saved on the standalone-recovery branch. No output from the previous local commit 952b26e is assumed available.

The target for 96 signed samples from 0 to 10 ms is a peak-normalized RMS error at most 7% for each planar waveform and 3% for each volume waveform. The reference enters only the offline comparison.

The air material table was regenerated using the November 2 SuperArc refined release's comsol_materials.py. See inputs/material-provenance.json for source identifiers, interpolation and extrapolation.
