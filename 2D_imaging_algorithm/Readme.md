### (Under construction)


# Synthetic 2D dataset (Shepp-Logan phantom, TM)

The data files for the 2D algorithms in this folder's parent are hosted on Kaggle, not on GitHub, because they are too large for a GitHub repository:

**https://www.kaggle.com/datasets/mshifatulislam/synthetic-dataset-2d**

Licence of the data: [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) (public domain).

## Contents

Each case is a folder named `Shepplogan_<number of antennas>_SNR<SNR in dB>`, holding one file, `MW_CS_shepplogan.mat`:

| Folder | Antennas | SNR of the scattered-field data |
|---|---|---|
| `Shepplogan_12_SNR40` | 12 | 40 dB |
| `Shepplogan_16_SNR40` | 16 | 40 dB |
| `Shepplogan_32_SNR100` | 32 | 100 dB |

Each file holds the data at several frequencies. The variables used by the algorithms are:

- `params`: frequencies (`params.f_array`), background permittivity at each frequency (`params.epsc_b`), the inversion grid (`params.N`, `params.x_nE`, `params.y_nE`) and the antenna positions (`params.ant_coord`)
- `fields.E_ref_o`: incident field on the inversion grid, for each frequency and source
- `Ez_m`: measured (noisy) scattered field, one row per frequency
- `contrast_true`: the true contrast at each frequency, for comparison with the reconstructions

## Download

1. Open the Kaggle link above and go to the **Data** section.
2. Download the case folder you need, e.g. `Shepplogan_32_SNR100`, or click **Download** to get all three.
3. Put the case folder in this folder, so that the file sits at

   ```
   2D_imaging_algorithm/synthetic_dataset_2D/Shepplogan_32_SNR100/MW_CS_shepplogan.mat
   ```

On Kaggle each case folder contains a second folder with the same name. If your download has the folder twice (`Shepplogan_32_SNR100/Shepplogan_32_SNR100/MW_CS_shepplogan.mat`), copy only the inner folder here.

## Loading in MATLAB

Run from the `2D_imaging_algorithm` folder:

```matlab
f_idx = 16;                                   % which frequency to use
foldername = fullfile('synthetic_dataset_2D', 'Shepplogan_32_SNR100');
load(fullfile(foldername, 'MW_CS_shepplogan.mat'));

params_all = params;  fields_all = fields;
params.f        = params_all.f_array(f_idx);
params.eb       = squeeze(params_all.epsc_b(f_idx));
fields.E_ref_o  = squeeze(fields_all.E_ref_o(f_idx,:,:));
fields.E_s      = Ez_m(f_idx,:);
% the algorithms also need the receiver positions in params.rec_coord
```

`fullfile` builds the path with the right separator on Windows, macOS and Linux.
