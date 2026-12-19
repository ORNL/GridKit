# Signal inputs

[Voltage.solver.json](Voltage.solver.json) supplies the real and imaginary
voltage at bus 1 of the [three-bus server case](../../../../Network/CoSim/ThreeBusCoSimServer.case.json).
The synthetic [voltage history](voltage.csv) replaces the live connection.

Run from the build or install example directory with `DynamicSimulation Voltage.solver.json`.
The case records bus voltage magnitudes and generator speed in `server_mon.csv`.
