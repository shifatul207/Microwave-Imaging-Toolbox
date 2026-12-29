# Overview
1. This repository contains the algorithms, the main driver file and the Kaggle link for the datasets to explore synthetic 3D microwave imaging using ***Full vectorial Electric (E) fields***
2.  The dataset (Uploaded in Kaggle) consists of the Shepp-Logan phantoms illuminated at different frequencies (`f`) with a variable number of sources (n<sub>src</sub>) to get a set of scattered electric (e-field) data


## The BIM variants (BIM, DBIM, and VBIM) have been uploaded as well as the CSI/MRCSI
The algorithms are structurally similar, except the 2D scalar Green's function dyadic is replaced with the 3D vectorial Green's funciton dyadics

## Synthetic 3D SheppLogan Dataset 
The Kaggle link for the 3D imaging is shown below:

**https://www.kaggle.com/datasets/mshifatulislam/synthetic-dataset-3d-shepplogan-microwave-imaging**

The link contains the following directories, and will be populated with diverse configurations

|Directory name | nsrc | n<sub>h</sub> |  n<sub>v</sub> | pol (xyz)| 
|---|---|---|---|---|
| `shepplogan_3D_nsrc60` | 60  | 12 | 5| 111 | 
| `shepplogan_3D_nsrc40` | 40  | 8  | 5 | 001 |
| `TBA` |   |  | |  |
...

( Please use `shepplogan_3D_nsrc60` is the default datasets to test for the imaging algrorithms, it has large number of data and high SNR)

Here 

- `nsrc` is the number of sources = n<sub>h</sub> n<sub>v</sub>,  n<sub>h</sub> is the number of anetennas in a single z plane (similar to 2D assembly),  n<sub>v</sub> is the number of       antennas assembled vertically
- `pol` is the polarization of the point dipole souces along the x y and z axes. pol= z (001) would indicate a vertical electric dipole, pol= x,y,xy (100,01,110) would indicate a             horizontal electric dipole

# How to run the imaging algorithm

**It is recommeded that the 2D imaging algorithm piplelines are tested first before using the 3D imaging codes. Furthermore, the algorithms solve full-volumetric problems with exponentiall large number of unknowns. The working device may need more than 8GB of RAM. The codes are built to run on CPU, future versions may consider parallel thread or GPU acceleration**

The main driver file is `testing_algorithms_3D.m`. Before running the code, please follow the instructions below to set up the working environment:

1. Download this repository (i.e., `3D_imaging_algorithm_Efields`) and extract the files
2. Inside the folder, create a subfolder named `synthetic_datasets_3D`.
3. Download the desired (if not all) directories from Kaggle using the above link. Save the unzip the files inside this folder.

The directory containing the datafiles may look something like this:

`...\3D_imaging_algorithm_Efields\synthetic_datasets_3D\shepplogan_3D_nsrc60\MW_shepplogan3D_fxxxxMHz_SNRyydB_polppp.mat`

The main file `testing_algorithms_3D.m` and all algorithms should be inside the folder `...\3D_imaging_algorithm_Efields`

4. Run the main file. The uploaded codes are tested with MATLAB 2025b

# Using different algorithms and modes

1. **Choice of algorithm:** Set `alg_idx` to choose from BIM, DBIM, VBIM, CSI and MRCSI algorithms
2. **Choice of modes**: There are three modes a) `singlefreq`, b) `hopping`, c) `group`. Set true to activate each mode

** The 3D imaging codes take much longer to run due to the high number of source-receiver points and the volumetric forward and inverse problem.To check if the codes are working propoerly, the user can set `singlefreq=Tree` only, with `f_idx_max=2`. If the BIM variants are used, then run with only 5 iterations, if CSI variants are used, then run with only 100 iterations as a sanity check.

# Controlling different variables

1. **The operating frequency:** change `f_idx_max`: A value of 1 (minimum) would correspond 100 MHz and 16 (maximum) would correspond 1600 MHz frequencies. For single frequency imaging, this is the working frequency. From frequency hopping, the imaging always starts from 100 MHz and gradually updates to `f_idx_max`
2. **The forward solver:** The forward solvers are needed for the Born Iterative Method (BIM) variants, namely BIM, DBIM and VBIM.<br>
   There are two options: a) `ns` b) `gmres`
   - `ns` performs a one step Neumann series expansion using FFT-based matrix multiplication. This is the cheapest inexact solution, but also the most inaccurate. The algorithm blows up at higher frequencies (>700 MHz etc)
   - `gmres` performs the gmres algorithm, which can be made both exact or inexact by choosing a small/large number of Krylov vectors ( defined by `params.state_niter_max`). 
3. **Preconditioning:** When the forward solver is ns or gmres, the inexact solution can be further refined with a cheap preconditioning step using the extended Born approximation (eba). `params.eba= true` enables the eba. Both ns and gmres converge somewhat better in the presence of eba preconditioning, allowing for a faster algorithmic solution for the BIM variants.
4. **Regularization:** For the BIM variants, change `params_BIM.gamma_rel= 1e-2 / params_CSI.gamma_rel = 1e-4`. For CSI variants, they may be set to zero. A high regularization will result in fast, smooth, convergent solution with less accurate images. A low regularization will result in sharp, accurate images at the risk of oscillatory convergence behaviour, probably even diverging
5. **Number of iterations:** Set `params_BIM.niter/ params_CSI.niter`. For BIM variants, this can be &le; 20; for CSI variants, it needs to be &ge; 500. CSI variants converges much slowly that BIM variants and therefore takes a bit more time.

# Use source-receiver activation.

 `use_active_Rx= true/false` defines the number of active source and receivers. The default is `false`, which the multiillumination approach with reciprocity applied. i.e., only one source acts as a transmitter and all other sources act as receivers. The reciprocity relation discards all receivers with indices j<=i, i is the active source index.
 
 If  `use_active_Rx= true`, then only the active receivers for each source will be used for imaging. To do that, run the following code first before running the main driver file.
 
 **`define_active_Rx3D` or define_active_Rx3D( n<sub>h</sub>, n<sub>v</sub>)**

The code can be used to activate a set of receivers. Typically, receivers at the source neighborhood do not bear much information while increasing the data space. Once the above code is ran, a text file with names `active_Rx_nsrc<nsrc>.txt` will be generated, which is called in the main driver file.

# Visualization

For visualization of volumetric images, the main file can show the slices, as well as a .gif image for volumetric visualization

- `make_gif= True/False` will save the resultant gif file for future visualization
- `ix,iy,iz=[],[],[]` are the volumetric slices for visualization. The default is the central slices along x, y and z axes.

# File format:
   MatV7.3, needs to use hdf5 in python to load.

# Important variables and strucutures inside the dataset

- `DIM_XY`  : =0.25, is the dimension of the imaging domain along the xy plane
- `DIM_Z`   : =0.2 is the imaging dimension along the xz/yz planes.
- `N_fwd`   : [128,128,102] is the number of discretized voxels for the forward solver. Scaled accordingly to the dimensions to create cubic cells.
- `N_inv`   : [N<sub>x</sub>,N<sub>y</sub>,N<sub>z</sub>], N<sub>i</sub> is the discrete grid size along the axis i.
  
- `contrast_true`: N &times; 1; N= N<sub>x</sub> N<sub>y</sub> N<sub>z</sub> are the flattened true contrasts of the SheppLogan Phantoms at different working frequencies.
- `E_s_clean`: 3M &times; 1; is the complex-valued scattered field vector at each frequency. These are data that are not corrupted by noise<br>
  The data are extracted using the multiillumination approach (when one source transmits and all other sources receive fields), and then using the reciprocity formulation, M = n<sub>src</sub>(n<sub>src</sub> &minus; 1)/2 unique scattered fields are extracted. 

## params
- `f`      : is the working frequency
- `eb`     : is the complex dielectric constant of the background medium. Needed to construct the green's functions
- `[Nx,Ny,Nz]`  : =[N<sub>x</sub>,N<sub>y</sub>,N<sub>z</sub>], is the discretized grid for the inverse problem
- `masking`     : A masking vector to suppress undesirable regions for imaging (i.e., source neighborhood) , assuming there is no contrast in the masking region
- `geom`        : An internal structure with the following keys: <br>
  -  `x,y,z`  : N &times; 1 are the x,y and z coordinates of the center of each cubic voxel
  -  `an`     : Richmod's radius to construct the Green's functions.
  -  `rec`    : M &times; 3; Is the coordinate of each receiver assuming multiillumination and reciprocity

## fields: 
A structure with the following keys
- `E_ref_o`: 3N &times; nsrc; is the background reference field for each source, at the working frequency with the background reference. Column i correspond to the E-fields from source i. The three polarization are stacked vertically in the form [Ex; Ey; Ez], so the column length is 3N
- `E_s`    : 3M &times; 1 is the noise added copy of `E_s_clean`

## ant
- `ant_coord`  : nsrc &times; 3 Coordinate of the antennas
- `pol`        : polarization normalized ‖pol‖<sub>2</sub> = 1
- `pairs`      : Active transmitter-receiver pairs under reciprocal assumption, in the order of `E_s`
- `ant_rad`    : =0.12m, is the radius of the sphere on which the antennas reside
- `n_ring`     : = n_<sub>h</sub>, is the number of antennas in each ring
- `z_rings`    : 1 &times;  n_<sub>v</sub>, contains the vertical coordinates of the rings.  

## Other variables
-  `ell`       : A structure to define the coordinates, major, minor axes and the rotation of the SheppLogan objects
-  `SNR_used`  : Applied noise in SNR (dB)
-  `epsc`      : 1 &times; 6 array, containing the complex dielectric constant of each object at that given frequency

## Example of a reconstructed image

<img width="760" height="353" alt="CSI_f600MHz_zslices" src="https://github.com/user-attachments/assets/8c09d4af-d303-4a4e-8d90-a6ac7ca9bce3" />

<img width="760" height="353" alt="VBIM_hopping_f1200MHz_zslices" src="https://github.com/user-attachments/assets/73641ecc-7c9b-47e8-94e3-d73c51b6e684" />






