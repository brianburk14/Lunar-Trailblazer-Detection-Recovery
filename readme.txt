Install:
MATLAB
Mice Toolkit, de440.bsp, and leapsecond kernel

Links to for Installation:
Mice toolkit - https://naif.jpl.nasa.gov/naif/toolkit_MATLAB.html
de440.bsp - https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/de440s.bsp
leap second kernel - https://naif.jpl.nasa.gov/pub/naif/generic_kernels/lsk/naif0012.tls.pc

In MATLAB:
Set the current path in the directory bar in the current folder (outside of analysis, exported data, figures, raw data, and src)
The files that integrate the equations of motion utilize the Mice toolkit, which are to be modified with the user's current directory location
addpath('...\mice\src\mice');
addpath('...\mice\lib');
addpath('...\mice\include');
cspice_furnsh('...\mice\de440s.bsp');
cspice_furnsh('...\mice\naif0012.tls.pc');

Expected runtime for each script:
RefTrajectoryPropagation.m: Around 1 min
BatchFilterPrelim.m: Around 20 sec
BatchFilterFinal.m: Around 1 min
KalmanFilterPrelim.m: Around 1 min
KalmanFilterFinal.m: Around 2 min
ManeuExec.m: Around 2 min

The KalmanFilterFinal.m generates the data in the exported data folder, so it needs to run and generate the data before running ManeuExec.m
