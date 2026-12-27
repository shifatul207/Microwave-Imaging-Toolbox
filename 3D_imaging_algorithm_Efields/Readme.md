## Under contruction
# Overview
1. This repository contains the algorithms, the main driver file and the Kaggle link for the datasets to explore synthetic 3D microwave imaging using ***Full vectorial Electric (E) fields***
2.  The dataset (Uploaded in Kaggle) consists of the Shepp-Logan phantoms illuminated at different frequencies (`f`) with a variable number of sources (n<sub>src</sub>) to get a set of scattered electric (e-field) data


## The BIM variants (BIUM, DBIM, and VBIM) have been uploaded as well as the CSI/MRCSI
The algorithms are structurally similar, except the 2D scalar Green's function dyadic is replaced with the 3D vectorial Green's funciton dyadics

## Synthetic 3D SheppLogan Dataset 
The Kaggle link for the 3D imaging is shown below:

**https://www.kaggle.com/datasets/mshifatulislam/synthetic-dataset-3d-shepplogan-microwave-imaging**

The link contains the following directories, and will be populated with diverse configurations

|Directory name | nsrc | n<sub>h</sub> |  n<sub>v</sub> | pol (xyz)| 
|---|---|---|---|---|
| `shepplogan_3D_nsrc60` | 60  | 12 | 5| 111 |
| `TBA` |   |  | |  |
| `TBA` |   |  | |  |
...

Here 

- `nsrc` is the number of sources = n<sub>h</sub> n<sub>v</sub>,  n<sub>h</sub> is the number of anetennas in a single z plane (similar to 2D assembly),  n<sub>v</sub> is the number of       antennas assembled vertically
- `pol` is the polarization of the point dipole souces along the x y and z axes. pol= z (001) would indicate a vertical electric dipole, pol= x,y,xy (100,01,110) would indicate a             horizontal electric dipole

# How to run the imaging algorithm

**It is recommeded that the 2D imaging algorithm piplelines are tested first before using the 3D imaging codes. Furthermore, the algorithms solve full-volumetric problems with exponentiall large number of unknowns. The working device may need more than 8GB of RAM, with possible aid from GPU to boost computational time.**

The main driver file is `testing_algorithms_3D.m`. Before running the code, please follow the instructions below to set up the working environment:

1. Download this repository (i.e., `3D_imaging_algorithm_Efields`) and extract the files
2. Inside the folder, create a subfolder named `synthetic_datasets_3D`.
3. Download the desired (if not all) directories from Kaggle using the above link. Save the zip files inside this folder.

The directory containing the datafiles may look something like this:

`...\3D_imaging_algorithm\synthetic_datasets_3D\shepplogan_3D_nsrc60\MW_shepplogan3D_fxxxxMHz_SNRyydB_polppp.mat`

The main file `testing_algorithms_3D.m` and all algorithms should be inside the folder `...\3D_imaging_algorithm`

4. Run the main file. The uploaded codes are tested with MATLAB 2025b

# Using different algorithms and modes







