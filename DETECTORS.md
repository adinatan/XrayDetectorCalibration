# Detector layouts

Each row describes the MATLAB input accepted by this package. A trailing singleton dimension may be omitted. Run `detector_layout('epix2m')` for chip or module details. Use the measured pixel maps for the actual experiment.

- Mapped = 1 requires image, X, Y, Z and positive-good mask arrays with identical dimensions. The first two axes can be exchanged together. Panels come last. For psana arrays ordered [panel, slow, fast], apply `permute(A,[3 2 1])` to **every** array. For packed quadrants or ASICs, first unpack consistently with the survey.
- Mapped = 0 expects one [row, column] frame. Only the image and optional mask fields apply. Supply an effective square pitch in micrometres where the table shows []. Full frames include gap rows and columns. For cropped frames use flat, supply a gap mask and adjust the origin.
- A shape of [] accepts user-defined dimensions. The mapped adapter estimates pitch from the median pixel area if omitted. The flat and Rayonix adapters require pitch. Supply a distortion-corrected image for Rayonix.
- Use cfg.fields to change any variable name. Verify sensor revisions, rebinning, gain correction, module order, and mask conventions locally. Presets describe exported arrays and do not decode raw XTC, HDF5 or CBF.
- The short aliases epix10ka2m and epix10k2m resolve to epix2m. pilatus3_2m resolves to pilatus2m. Use cfg.cdte=true for the additional PILATUS3 or full-module EIGER2 CdTe seam mask when applicable. Always supply a sensor mask for known defects.

| Detector | Shape | Pitch µm | Mapped | Default fields in image, X, Y, Z, mask order |
|---|---|---:|---:|---|
| jungfrau500k | [1024 512 1] | 75 | 1 | imJF, xJF, yJF, zJF, mask0 |
| jungfrau1m | [1024 512 2] | 75 | 1 | imJF, xJF, yJF, zJF, mask0 |
| jungfrau2m | [1024 512 4] | 75 | 1 | imJF, xJF, yJF, zJF, mask0 |
| jungfrau4m | [1024 512 8] | 75 | 1 | imJF, xJF, yJF, zJF, mask0 |
| jungfrau8m | [1024 512 16] | 75 | 1 | imJF, xJF, yJF, zJF, mask0 |
| epix10k | [384 352 1] | 100 | 1 | im10k2M, x2M, y2M, z2M, mask0 |
| epixquad | [384 352 4] | 100 | 1 | im10k2M, x2M, y2M, z2M, mask0 |
| epix2m | [384 352 16] | 100 | 1 | im10k2M, x2M, y2M, z2M, mask0 |
| epix100a | [768 704 1] | 50 | 1 | image, x, y, z, mask |
| cspad2x2 | [388 185 2] | 109.92 | 1 | image, x, y, z, mask |
| cspad | [388 185 32] | 109.92 | 1 | image, x, y, z, mask |
| pilatus100k | [195 487 1] | 172 | 0 | image, x, y, z, mask |
| pilatus200k | [407 487 1] | 172 | 0 | image, x, y, z, mask |
| pilatus300k | [619 487 1] | 172 | 0 | image, x, y, z, mask |
| pilatus300kw | [195 1475 1] | 172 | 0 | image, x, y, z, mask |
| pilatus900k | [619 1475 1] | 172 | 0 | image, x, y, z, mask |
| pilatus1m | [1043 981 1] | 172 | 0 | image, x, y, z, mask |
| pilatus2m | [1679 1475 1] | 172 | 0 | lab6_avg, x, y, z, mask |
| pilatus6m | [2527 2463 1] | 172 | 0 | image, x, y, z, mask |
| pilatus4_260k | [530 513 1] | 150 | 0 | image, x, y, z, mask |
| pilatus4_260kw | [255 1033 1] | 150 | 0 | image, x, y, z, mask |
| pilatus4_1m | [1080 1033 1] | 150 | 0 | image, x, y, z, mask |
| pilatus4_2m | [1630 1553 1] | 150 | 0 | image, x, y, z, mask |
| pilatus4_4m | [2180 2073 1] | 150 | 0 | image, x, y, z, mask |
| eiger500k | [514 1030 1] | 75 | 0 | image, x, y, z, mask |
| eiger1m | [1065 1030 1] | 75 | 0 | image, x, y, z, mask |
| eiger4m | [2167 2070 1] | 75 | 0 | image, x, y, z, mask |
| eiger9m | [3269 3110 1] | 75 | 0 | image, x, y, z, mask |
| eiger16m | [4371 4150 1] | 75 | 0 | image, x, y, z, mask |
| eiger2_250k | [512 512 1] | 75 | 0 | image, x, y, z, mask |
| eiger2_500k | [512 1028 1] | 75 | 0 | image, x, y, z, mask |
| eiger2_1m | [1062 1028 1] | 75 | 0 | image, x, y, z, mask |
| eiger2_1mw | [512 2068 1] | 75 | 0 | image, x, y, z, mask |
| eiger2_2mw | [512 4148 1] | 75 | 0 | image, x, y, z, mask |
| eiger2_4m | [2162 2068 1] | 75 | 0 | image, x, y, z, mask |
| eiger2_9m | [3262 3108 1] | 75 | 0 | image, x, y, z, mask |
| eiger2_16m | [4362 4148 1] | 75 | 0 | image, x, y, z, mask |
| rayonix | [] | [] | 0 | image, x, y, z, mask |
| flat | [] | [] | 0 | image, x, y, z, mask |
| mapped | [] | [] | 1 | image, x, y, z, mask |
| epixhr2x2 | [384 288 1] | 100 | 1 | image, x, y, z, mask |
| epixm320 | [384 192 4] | 50 | 1 | image, x, y, z, mask |
| epixuhr | [192 168 4] | 100 | 1 | image, x, y, z, mask |
| pnccd | [512 512 4] | 75 | 1 | image, x, y, z, mask |
