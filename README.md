# Method of Moments (MoM) for 2D/1D Problems 

This project demonstrates application of MoM, also known as the _Moment Method (MM)_ or the _Boundary Element Method (BEM)_, using **_Point Matching_** and **_piecewise constant basis functions_**, to Integral Equations (IE) describing the follwoing problems:
* Scattering from PEC circular cylinder:
  * 2D **_Electric Field Integral Equation_** (EFIE) for TMz polarization  
    _This problem is the numerical equivalent of Equation 11-97 of Ref.[2]_  
  * 2D **_Magnetic Field Integral Equation_** (MFIE) for TEz polarization  
    _This problem is presented in Example 12-6 (and is the numerical equivalent of Equation 11-113) of Ref.[2]_
* Electrostatic charge distribution for a conducting plate  
* Electrostatic charge distribution for a conducting rod  
   _This problem is presented in Example 12-1 of Ref.[2]_  

## References

[1]. 2022. Gibson. The Method of Moments in Electromagnetics. 3rd Edition  
[2]. 2012. Balanis. Advanced Engineering Electromagnetics. 2nd Edition  
[3]. 2009. Chew. Tong. Hu. IE Methods for Electromagnetic and Elastic Waves  

## How to Run

* To run simulations (with problem 1 as an example):
  1. `cd` to the main project directory
  2. `./run/run_problem_1.sh`

## Problems 1 & 2: Current Distribution on Infinite PEC Cylinder 

|     |     |
|:---:|:---:|
| **TMz Incident Wave** | **TEz Incident Wave** |
| ![][fig_1_1]          | ![][fig_1_2]          |

[fig_1_1]:experiments/01/data.png
[fig_1_2]:experiments/02/data.png

## Problems 3 & 4: Charge Distribution on PECs Held at a Constant Potential

|     |     |
|:---:|:---:|
| **Plate**    | **Rod**      |
| ![][fig_2_1] | ![][fig_2_2] |

[fig_2_1]:experiments/03/data.png
[fig_2_2]:experiments/04/data.png

