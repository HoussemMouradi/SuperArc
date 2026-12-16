# SuperArc archived runs

[Source, solver guide and reproduction commands](https://github.com/HoussemMouradi/SuperArc/tree/main/cases/lvcb-cpp)

Use the 2D and 3D folders for the selected runs. Download all numbered ZIPs in the chosen folder. Each archive opens independently. Extract every part into the same directory and open `ParaView/arc.vtk.series` in the extracted model. The 3D mesh represents one half of the device. Temperatures and pressure in solids are placeholders.

```sh
git clone --depth 1 --single-branch --branch standalone-results https://github.com/HoussemMouradi/SuperArc.git saved
cd saved
sha256sum -c SHA256SUMS
for file in 2D/*.zip 3D/*.zip; do unzip -q "$file" -d extracted; done
```

The root of each extracted model contains a full-step trace, comparison plots, metrics, the matched 96 samples, an MP4 and stage restart records. Use the time in seconds in the series file. Movie frames are equally spaced in playback and cover unequal physical intervals.

## Intermediate checkpoints

The checkpoint folder preserves original stage outputs, including sensitivity cases. These are optional if using the selected bundles. The numbers in the filenames are archive parts, not physical times. The C++ fingerprint protects mesh and table identity. The command line selects each stage's force discretization and maximum step.

| Files under checkpoints | Physical interval | Direct force fraction | Contents |
| --- | --- | --- | --- |
| 2d-c5-first-pass | 0 to 10 ms | 0 | Earlier 5 mm planar run, superseded by the 6 mm case |
| 3d-0000-0250us | 0 to 0.25 ms | 0.6 | Common 3D opening |
| v2, v3, v4, v5 | 0.25–1, 1–2, 2–5, 5–10 ms | 0.6 | Baseline sensitivity |
| high, h3, h4, h5 | 0.25–1, 1–2, 2–5, 5–10 ms | 0.9 | Direct-force sensitivity |
| high06 | 0.25 to 0.6 ms | 0.9 | First part of high with its own checkpoint |
| project | 0.6 to 1.2 ms | 0 | Constrained nodal projection |
| j3, j4 | 1.2–2, 2–5 ms | 0.6 | Selected staged run before cooling |

The selected 3D series joins the common opening, high06, project, j3, j4 and the 5–10 ms cooling calculation. The final bundle holds the full joined trace. If reconstructing the two sensitivity cases, extract the common opening and the relevant files listed above and use `tools/bundle.py` from the source repository. Its path list must follow chronological order. Check the comparison outputs before interpreting the trial cases. The baseline misses the voltage target.
