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






