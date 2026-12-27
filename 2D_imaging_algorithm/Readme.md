# Overview

1. This repository contains the algorithms, the main driver file and the Kaggle link for the datasets to explore synthetic 2D microwave imaging
2. The dataset consists of the Shepp-Logan phantoms illuminated at different frequencies (`f`) with a variable number of sources (n<sub>src</sub>) to get a set of scattered electric (e-field) data

## Currently, the two major variants, namely the Born Iterative (BIM) [R1-R4] and Contrast Source Inversion (CSI) [R5] frameworks are uploaded

# Synthetic 2D dataset (Shepp-Logan phantom, TM)

The link for the data files in Kaggle is below; the dataset may be augmented with more diverse sets:

**https://www.kaggle.com/datasets/mshifatulislam/synthetic-dataset-2d**

The link currently contains the following directories

| Directories | nsrc | SNR of the scattered-field data |
|---|---|---|
| `Shepplogan_12` | 12  | 40 dB|
| `Shepplogan_16` | 16 | 40 dB|
| `Shepplogan_32` | 32 | 100 dB|

Inside each directory, there is only one file with filename `MW_CS_shepplogan.mat` which contains the dataset for imaging


# How to run the imaging algorithm

The main driver file is `Test_algorithms_2D.m`. Before running the code, please follow the instructions below to set up the working environment:

1. First, download this repository (i.e., `2D_imaging_algorithm`) and extract the files
2. Inside the folder, create a subfolder named `synthetic_datasets_2D`.
3. Download the desired (if not all) directories from Kaggle which is listed above. Save the zip files inside this folder.
   

## Make sure that that unzipped files not have have duplicate folders inside. Specifically, make sure that the folders point to the datafile as follows:

### 2D_imaging_algorithm\synthetic_datasets_2D\Shepplogan_xx\MW_CS_shepplogan.mat

The parent folder `2D_imaging_algorithm` may have the files distributed as shown below

<img width="2825" height="1589" alt="folders" src="https://github.com/user-attachments/assets/2d124937-19d4-4146-8eaa-a18e95ccd2da" />

4. Open `Test_algorithms_2D.m` in Matlab. The codes were run and tested with version 2025b.
5. Run the code

# Use different algorithms and modes

1. **Choice of algorithm:** Set `alg_idx` to choose from BIM, DBIM, VBIM, CSI and MRCSI algorithms
2. **Choice of modes**: There are three modes a) `singlefreq`, b) `hopping`, c) `group`. Set true to activate each mode
3. Play around!

# Use source-receiver activation.

 `use_active_Rx= true/false` defines the number of active source and receivers. The default is `false`, which the multiillumination approach with reciprocity applied. i.e., only one source acts as a transmitter and all other sources act as receivers. The reciprocity relation discards all receivers with indices j<=i, i is the active source index.
 
 If  `use_active_Rx= true`, then only the active receivers for each source will be used for imaging. To do that, run the following code first before running the main driver file.
 
 `define_active_Rx(n_src)`

 The code can be used to activate a set of receivers. Typically, receivers at the source neighborhood do not bear much information while increasing the data space. Once the above code is ran, a text file with names `active_Rx_nsrc<nsrc>.txt` will be generated, which is called in the main driver file.


# Controlling different variables

1. **The operating frequency:** change `f_idx_max`: A value of 1 (minimum) would correspond 100 MHz and 16 (maximum) would correspond 1600 MHz frequencies. For single frequency imaging, this is the working frequency. From frequency hopping, the imaging always starts from 100 MHz and gradually updates to `f_idx_max`
2. **The forward solver:** The forward solvers are needed for the Born Iterative Method (BIM) variants, namely BIM, DBIM and VBIM.<br>
   There are three options: a) `lu`, b) `ns` c) `gmres`
   - `lu` solves the forward problem in an exact sense, which gives the best possibility for algorithmic convergence, but requires matrix inversion, so computationally worst, and not applicable for 3D imaging problems (see the 3D_imaging_algorithm section)
   - `ns` performs a one step Neumann series expansion using FFT-based matrix multiplication. This is the cheapest inexact solution, but also the most inaccurate. The algorithm blows up at higher frequencies (>700 MHz etc)
   - `gmres` performs the gmres algorithm, which can be made both exact or inexact by choosing a small/large number of Krylov vectors ( defined by `params.state_niter_max`). The inexact solution is the fastest, somewhat better than `ns`, the exact solution is the most accurate, but becomes linearly expensive in computation.
3. **Preconditioning:** When the forward solver is ns or gmres, the inexact solution can be further refined with a cheap preconditioning step using the extended Born approximation (eba). `params.eba= true` enables the eba. Both ns and gmres converge somewhat better in the presence of eba preconditioning, allowing for a faster algorithmic solution for the BIM variants.
4. **Regularization:** For the BIM variants, change `params_BIM.gamma_rel= 1e-3 / params_CSI.gamma_rel (=0)`. For CSI variants, they may be set to zero. A high regularization will result in fast, smooth, convergent solution with less accurate images. A low regularization will result in sharp, accurate images at the risk of oscillatory convergence behaviour, probably even diverging
5. **Number of iterations:** Set `params_BIM.niter/ params_CSI.niter`. For BIM variants, this can be &le; 20; for CSI variants, it needs to be &ge; 500. CSI variants converges much slowly that BIM variants and therefore takes a bit more time.


It is to be noted that the combination ns+eba is essentially the EBIM algorithm [1] we have proposed before. It was later realized that the supposed gain is only visible at much higher contrasts that may not be biologically or physically relevant. Therefore, as the next step, instead of using a full scattering tensor (not applicable in 3D), we are using the EBA preconditioner [R6] to speed up computation without compromising accuracy.

# Variables inside the dataset

- `contrast_true`: 16 &times; 80 &times; 80; are the true contrasts of the SheppLogan Phantoms at different working frequencies.<br>
  n_f=16 is the number of frequency points, N= 80 is the discretized number of pixels along x and y axes, respectively.
- `CS_true`: n_f &times; N<sup>2</sup> &times; nsrc; are the true contrast sources/ induced currents at each point inside the imaging object. Each source has a unique contrast source.<br>
  nsrc is the number of sources (`={12,16,32}`)
- `Ez_m_clean`: n_f &times; M; is the complex-valued scattered field vector at each frequency. These are data that are not corrupted by noise<br>
  The data are extracted using the multiillumination approach (when one source transmits and all other sources receive fields), and then using the reciprocity formulation, M = n<sub>src</sub>(n<sub>src</sub> &minus; 1)/2 unique scattered fields are extracted
- `Ez_m`: n_f &times; M; is the complex-valued noisy scattered field vector at each frequency.
- `fields`: A structure with only one field (key)
  - `E_ref_o`: n_f &times; N<sup>2</sup> &times; n<sub>src</sub>; is the background reference field for each sources. This is typically known as apriori through appropriate simulations, and are needed to initiate several iterative imaging algorithms such as the BIM variants
- `geometry`: A structure with the following keys
  - `x_nE`: N<sup>2</sup> &times; 1; are the x coordinates of the reconstruction pixels.
  - `y_nE`: N<sup>2</sup> &times; 1; are the y coordinates of the reconstruction pixels.
  - `profile`: The true dielectric distribution of the SheppLogan phantoms; this variable is auxiliary and will be removed in the later editions
- `sources`: A structure with the following keys
  - `src_rad`: 0.125 meters; the phantoms are surrounded with a set of sources in circular assembly, and the radius of the assembly is defined by this variable. Also useful for masking the imaging domain (`params.masking`), which suppresses the singularity residuals from the source neighborhood.
  - `n_src`: n<sub>src</sub> is the number of sources.

## `params` : A set of parameters that are needed for the algorithms and some variables that helped troubleshot data generation

Some of the variables are not needed and will be removed in next versions. The texts below only describe the useful ones

- `f_array`: 1 &times; n_f; A list of the working frequencies, required for `params.f` based on the choice of `f_idx_max`
- `epsc_b`: 1 &times; n_f; A list of the complex dielectric constant of the background reference medium, which is needed to define the contrasts, the Greens function and the passivity assumptions
- `epsc_obj`: n_f &times; 6; A list of the dispersive complex dielectric constant of the SheppLogan phantoms, which has 6 different regions. These are defined by the Debye dispersion relation with a reference starting frequency of 100 MHz
- `f`: The chosen frequency data from `f_array`, needed to run both the single frequency and hopping algorithms
- `eb`: The chosen background reference for the frequency `f`
- `masking`: N<sup>2</sup> &times; 1; suppresses the neighborhood of the sources assuming there is not contrast there. This helps the algorithms to be robust to numerical errors from the singularities near the sources
- `x_nE, y_nE`: The imaging inversion grid (see `geometry` above)
- `N`: =80 is the discretized number of pixels along x and y axes, respectively
- `N_fwd`: =200 is the discretized number of pixels to solve for the forward problem; the forward and inverse problems are considering separate grid spacings to alleviate possible inverse crimes
- `an`: The 'Richmonds Radius', needed to construct the discretized Green's function tensors for the MoM solvers in the both forward and inverse problems.
- `ant_coord`: The coordinates of the antennas in the circular assembly. Helps construct `params.rec_coord` to create the inverse domain Green's functions


# Example of reconstructed contrasts as images

Below are some examples of different images under different algorithms. `Shepplogan_32` has been used as the dataset as it has the highest number of data, highest SNR and the inverse problem is best defined.

<img width="3116" height="1427" alt="images" src="https://github.com/user-attachments/assets/788622f7-182b-460b-8866-c9c690baaa36" />

As the frequency goes up, the computational requirement goes up to reach the best solutions. For example, up to 800 MHz, the ns with eba was sufficient for accurate convergent solutions. At 1200 MHz, BIM shows traces of divergence (see the artifacts). At 1400 MHz, DBIM break apart with ns+eba, and either lu, or gmres+eba with params.state_niter_max>>1 is reeded to reach stability. The reader is encouraged to explore different regularization, forward solvers, eba preconditioning and Krylov vectors (i.e., state_niter_max) as variables to get further insights.


# Please cite our following papers if you find the codes and datasets useful:

[1] M. S. Islam, M. Asiful Islam and A. Kiourti, "Improved Microwave Imaging With the Extended Born Iterative Method," in IEEE Transactions on Antennas and Propagation, vol. 74, no. 1, pp. 848-858, Jan. 2026, doi: 10.1109/TAP.2025.3620041.

[2] TBA

[3] TBA

# References for supplementary studies

[R1] Wang, Y. M., and Weng Cho Chew. "An iterative solution of the two‐dimensional electromagnetic inverse scattering problem." International journal of imaging systems and technology 1.1 (1989): 100-108.

[R2] Chew, Weng Cho, and Yi-Ming Wang. "Reconstruction of two-dimensional permittivity distribution using the distorted Born iterative method." IEEE transactions on medical imaging 9.2 (1990): 218-225.

[R3] Guo, Lei, et al. "Calibrated frequency-division distorted born iterative tomography for real-life head imaging." IEEE Transactions on Medical Imaging 41.5 (2021): 1087-1103.

[R4] Zaiping, Nie, et al. "Variational Born iteration method and its applications to hybrid inversion." IEEE transactions on geoscience and remote senseing 38.4 (2000): 1709-1715.

[R5] Abubakar, Aria, Peter M. Van den Berg, and Jordi J. Mallorqui. "Imaging of biomedical data using a multiplicative regularized contrast source inversion method." IEEE Transactions on Microwave Theory and Techniques       50.7 (2002): 1761-1771.

[R6] Gao, Guozhong, and Carlos Torres-Verdin. "High-order generalized extended Born approximation for electromagnetic scattering." IEEE Transactions on Antennas and propagation 54.4 (2006): 1243-1256.
