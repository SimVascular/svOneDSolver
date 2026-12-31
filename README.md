<!--
Copyright (c) Stanford University, The Regents of the University of
              California, and others.

All Rights Reserved.

See LICENSE.txt for additional details.

Permission is hereby granted, free of charge, to any person obtaining
a copy of this software and associated documentation files (the
"Software"), to deal in the Software without restriction, including
without limitation the rights to use, copy, modify, merge, publish,
distribute, sublicense, and/or sell copies of the Software, and to
permit persons to whom the Software is furnished to do so, subject
to the following conditions:

The above copyright notice and this permission notice shall be included
in all copies or substantial portions of the Software.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS
IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED
TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A
PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER
OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL,
EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO,
PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
-->

## About svOneDSolver

svOneDSolver is a c++ code that solves for blood pressure and flow in deformable 1D hemodynamic networks. 

It is the result of contributions from various members of the Taylor's lab at Stanford. 
Some of the main contributors are I. Vignon-Clementel, N. Wilson, J. Wan, B. Steele, G.R.Feijoo, S.A.Spicer, S.Strohband,T.J.R. Hughes and C.Taylor.

The one-dimensional equations for the flow of a Newtonian, incompressible fluid in a deforming, elastic domain consist of the continuity equation, a single axial momentum balance equation, a constitutive equation, and suitable initial and boundary conditions. 

## Usage
Usage assumes that you have built from the source as described below.

### Basic usage
There are three supported usages for the generated executable. 
* The quotations around the input args are optional
* Input file paths can be specified as a local file name or an absolute path

#### 1. Run simulation using a legacy input file
Run the simulation with with a legacy ".in" input file.
~~~
svOneDSolver "<inputFileName>.in"
~~~

#### 2. Convert legacy input file to JSON
Convert a legacy input file to a JSON input file
~~~
svOneDSolver -legacyToJson "<inputFileName>.in" "<jsonInputFile>.json"
~~~

#### 3. Run simulation using a JSON input file
Run the simulation using a JSON input file
~~~
svOneDSolver -jsonInput "<jsonInputFile>.json"
~~~

### Comparing timesteps in a legacy coronary case

In the [coronary pressure example](Tests/SystemTests/cases/Left_coronary_inlet_pressure_wave_outlet_coronary.in), changing only the timestep from 5 ms to 1 ms shortens the run from 2 s to 0.4 s. It also changes how often the solver saves results.

The first three fields after `SOLVEROPTIONS` determine both intervals. Multiply the timestep by the total step count for the run duration and by the steps between saves for the output interval.

| Timestep (s) | Steps between saves | Total steps | Duration (s) | Output interval (ms) |
| --- | --- | --- | --- | --- |
| 0.005 | 10 | 400 | 2 | 50 |
| 0.001 | 10 | 400 | 0.4 | 10 |
| 0.001 | 50 | 2000 | 2 | 50 |

The first and third rows cover the same time and save every 50 ms. A peak can still fall between saves. To inspect it, set the second field to `1` in both runs, check the logged times and compare the same vessel location and beat. Compare successive beats to check for startup effects.

See [issue #127](https://github.com/SimVascular/svOneDSolver/issues/127) for the reported example.

### Manually run tests
System and unit tests can be run using ctest and pytest commands. 

The following assume:
* A source folder "svOneDSolver/" and a neighboring build folder "svOneDSolver_build/"
* The source has been built the using "cmake" and "make" commands (as described above)

#### Unit tests
Navigate to the build folder and run the ctest command.

~~~
ctest
~~~

#### System tests
The system tests run simulations and verify some of the resulting output. 

You must have python and pytest installed.

Navigate to the source folder, and run the following:

~~~
pytest Tests/SystemTests --relativeExePath="../svOneDSolver_build/bin/OneDSolver"
~~~

If the binary is in a different location, specify the correct location.

<details>
<summary>Running system tests in parallel</summary>
<br>

This offers some details for how to set up a python environment and install the relevant packages on linux, and then run the tests in parallel. Note that depending on the OS this setup process will vary, but the basic steps will remain the same.

Navigate to the source folder, and run the following:
    
```
sudo apt install python3-venv
python3 -m venv venv
source venv/bin/activate
pip install numpy pytest-xdist
```

With `xdist` available, run the tests in parallel (`-n <number of cores>`).
    
```
pytest Tests/SystemTests --relativeExePath="../svOneDSolver_build/bin/OneDSolver" -n auto
```
</details>

## Installation

### Prerequisites

The following software is required:

- Sphinx  (HTML Manual)
- SWIG Interface generator (Python Interface)
- MPI (mpi4py is used for running parameteric simulations from python)
- SuperLU_MT (if you would like to use this sparse solver)

### Generate makefiles with CMake

Out-of-source is the suggested build modality. To do this, first create a build folder (for example "OneDBin") as a sibling of the main source code folder (probably "svOneDSolver")

~~~
mkdir svOneDSolver_build
~~~

Change directory into svOneDSolver_build

~~~
cd svOneDSolver_build
~~~

Now you can use the ccmake (command line) or cmake-gui (Qt-based CMake GUI) to create the make files.
For example, using ccmake from the OneDBin folder type

~~~
ccmake ../svOneDSolver
~~~

Configure the code until CMake will let you generate the makefiles. Press "g" (ccmake) to generate the makefiles. See below for options

To build the code run (within "OneDBin")

~~~
make -j n
~~~

where n is the number of processors you want to use to build. 

### CMake Options

Three options are available in CMake:

- **buildPy** - Build Python Interface

- **buildDocs** - If ON the documentation is included. After running make, it can be built using
~~~
make docs
~~~
 
- **sparseSolverType** Use Sparse Matrix Solvers. 

### Sparse Solver Options

The discrete linear system of equations can be solver with various methods. 
These has a significant impact on the solver performance and total solution time. 
The following sparse solver options are available:

- **Skyline Solver**. This is a serial skyline matrix solver. 
- **SuperLU_MT Solver**. This is a sparse solver that performs factorization in parallel on a shared memory machine. To use SuperLU_MT you need to download and install its library before building svOneDSolver.
- **CSparse Solver**. This is a serial sparse solver. The source codes are included with the svOneDSolver source code, so it doesn't require the installation of external libraries. 

#### Skyline Solver

This is the default solver and does not require any external library to be installed. 
Solutions are typically one order of magniture slower with this solver then other sparse solver options. 

#### SuperLU_MT Solver

SuperLU_MT is a parallel direct linear solver for shared memory architectures. 
The source code for this library is available at  [this page](http://crd-legacy.lbl.gov/~xiaoye/SuperLU/).
The build functionality in svOneDSolver requires the user to specify the local installation folder for the library using the variable **SUPERLU_DIR**. Let's assume you have already downloaded the library, unzipped its content to, say, "path/to/folder/SuperLU_MT_3.0" and built the library through the make utility. From inside the OneDBin folder (see above) you only have to type the following cmake command:

~~~
cmake -DsparseSolverType="superlu" -DSUPERLU_DIR="path/to/folder/SuperLU_MT_3.0" ../svOneDSolver/
~~~

**NOTE**: svOneDSolver assumes that your SuperLU_MT library has been built using the **PTHREAD** library. Please follow the instruction below on how to built SuperLU_MT to make sure this is the case.

#### How to build the SuperLU_MT library so it works with svOneDSolver

Please refer to the documentation in the README file distributed with the SuperLU_MT library. 

Here we assume:

- You are in the "path/to/folder/SuperLU_MT_3.0" folder 
- You are using an Ubuntu operating system or equivalent.

For a different operating system and if you want to link SuperLU_MT to a different multithreading library, please refer to the SuperLU_MT installation documentation.

1. **Delete** your file make.inc.
2. **Copy** the file MAKE_INC/make.pthread one folder up and rename it as make.inc.
3. **Install** the BLAS library on your system and edit the BLASLIB entry in make.inc so that it points to the correct location of your system BLAS library:
~~~
BLASLIB = /YOUR-BLAS-PATH/libblas.a
~~~
4. **Build** the code by typing "make blaslib" and then "make". 

#### CSparse

CSparse is a coincise sparse linear algebra package. 
The source codes are publicly available at [this link](http://people.sc.fsu.edu/~jburkardt/c_src/csparse/csparse.html).
For convenience, these source code have been included in the svOneDSolver source code.

# Build status on Travis
[![Build Status](https://travis-ci.org/SimVascular/svOneDSolver.svg?branch=master)](https://travis-ci.org/SimVascular/svOneDSolver)
