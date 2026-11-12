# Synthetic Ultrasound RF Channel Data for Time-Harmonic Elastography

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24165060.svg)](https://doi.org/10.5281/zenodo.24165060)

This repository contains MATLAB code for generating synthetic ultrasound RF
channel data for time-harmonic elastography (THE). The framework
links numerically simulated shear-wave motion to pulse-echo ultrasound
simulation by encoding the motion into a time-varying acoustic scatterer
distribution. The known motion and material properties provide references for
studying ultrasound acquisition, beamforming and motion estimation.

The code accompanies the manuscript:

> Synthetic ultrasound data generation for time-harmonic shear-wave elastography

The two example scripts demonstrate the model types used in the manuscript:

- `sim_phantom_main.m`: a phantom-mimicking model with shear-wave propagation
  simulated by k-Wave and plane-wave ultrasound acquisition;
- `sim_liver_main.m`: a three-dimensional liver model with a tetrahedral mesh,
  precomputed FEM motion and diverging-wave ultrasound acquisition. The mesh
  and motion are supplied in `Liver-sim-data.h5`; this script does not run
  FreeFEM++.

## Overview

The simulation pipeline follows three main steps:

1. Compute or load a time-dependent shear-wave motion field.
2. Update the scatterer positions between ultrasound transmissions using the
   simulated motion and linear spatial interpolation.
3. Use Field II to generate synthetic pulse-echo RF channel data.

The RF channel data are the main output of the framework. Optional sections
compute ground-truth displacement on the ultrasound image grid, beamform the
RF data with USTB and estimate inter-frame displacement using autocorrelation.
The k-MDEV SWS reconstruction and quantitative analysis scripts used in the
manuscript are not included in this repository.

## Requirements

Required external toolboxes/software:

- [Field II](https://field-ii.dk/) for RF channel-data simulation.
- [k-Wave](http://www.k-wave.org/) for the phantom shear-wave simulation.
- [USTB](https://ultrasoundtoolbox.com/) for the optional beamforming and displacement estimation sections.

## Setup

1. Clone or download this repository:

   ```sh
   git clone https://github.com/unioslo/synthetic-the-rf-data-generation.git
   cd synthetic-the-rf-data-generation
   ```

2. Start MATLAB in the repository root.

3. Add the installed toolboxes to the MATLAB path and replace the placeholder
   paths in the main scripts:

   ```matlab
   addpath('/path/to/field_II/')
   addpath('/path/to/k-Wave/')
   addpath('/path/to/ustb/')
   ```

4. Review the simulation, transducer and probe-position settings in the main
   script. The phantom script uses `DATA_CAST = 'gpuArray-single'` by default,
   which requires a supported NVIDIA GPU. For CPU execution, set it to
   `'single'`. Skip the visualization sections when running without graphics.

5. Set `SAVE_DIR` near the end of the script to a complete output filename,
   such as `/path/to/results/phantom_data.mat`. The parent folder must exist.

To generate RF data without USTB, skip both the optional beamforming and
displacement-estimation sections. Remove `channel_data`, `autocorr_params`
and `displacement_estimation_autocorr` from the final `save` call. If the
ground-truth section is also skipped, remove `disp_gt` from that call.

## Running the Examples

### Phantom Model

Run:

```matlab
sim_phantom_main
```

### Liver Model

Run:

```matlab
sim_liver_main
```

## Main Outputs

The main scripts save:

- `RF`: simulated RF channel data from Field II;
- `disp_gt`: ground-truth displacement projected onto the ultrasound image
  direction, when computed;
- `channel_data`: a USTB object containing the RF data and acquisition metadata,
  when the USTB sections are run;
- `displacement_estimation_autocorr`: displacement estimated using USTB
  autocorrelation, when computed;
- probe position, orientation, scene depth and autocorrelation settings.

The RF array is arranged as:

```text
[samples, receive elements, transmits, frames]
```

The motion and ground-truth arrays describe intervals between RF frames, so
they have one fewer time sample than the RF data.

## Computation Time

The revised manuscript reports the following average RF generation times
for one frame on one MATLAB worker:

| Model | RF generation time | CPU hardware |
| --- | --- | --- |
| Phantom | 21 min/frame | AMD EPYC 7642 |
| Liver | 7.6 h/frame | AMD EPYC 7702 |

These timings describe the manuscript runs. Runtime depends on the hardware,
scatterer count, acquisition settings and attenuation. `FIELD_calc_RF.m`
assigns RF frames to workers using `parfor`.

## Citation

If you use this code, please cite the accompanying manuscript and the
[archived code](https://doi.org/10.5281/zenodo.21142261). The manuscript is
under review at *Ultrasonics*; the following is a provisional citation:

```bibtex
@unpublished{han2026syntheticTHE,
  title   = {Synthetic ultrasound data generation for time-harmonic shear-wave elastography},
  author  = {Han, Chaoran and N{\"a}sholm, Sven Peter and Austeng, Andreas and Sotoodeh Ziksari, Mahsa and Karabiyik, Y{\"u}cel},
  year    = {2026},
  note    = {Manuscript under review at Ultrasonics}
}
```

## License

This project is released under the BSD 3-Clause License. See
[`LICENSE`](LICENSE) for details.
