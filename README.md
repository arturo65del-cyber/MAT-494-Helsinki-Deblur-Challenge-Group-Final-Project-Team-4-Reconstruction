# MAT-494-Helsinki-Deblur-Challenge-Group-Final-Project-Team-4-Reconstruction

**Arizona State University**  
**MAT 494: Computational Methods for Image Processing**  
**Arturo Delgado**

The Helsinki Deblur Challenge group investigated solutions submitted by three teams. Teams 1, 4, and 16 were selected for this project. This repository contains the application and evaluation of Team 4's original UNIMORE deblurring algorithm, along with an attempt to improve its reconstruction performance.

For Team 4's original algorithm, a universal MATLAB application was created with additional diagnostics and performance metrics while retaining the original reconstruction mathematics. A second universal application was developed for the improved attempt. Both applications are self-contained `.m` files and do not require external MATLAB function files to run.

The applications allow users to select the HDC blur categories, sample number, font dataset, comparison-figure output, and MATLAB diagnostic output. The improved-attempt application additionally allows the user to select CPU or GPU processing. Both applications prompt the user to select the folder containing the HDC2021 datasets and the folder where generated outputs should be saved.
