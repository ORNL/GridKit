# Phasor dynamics co-simulation

The client and server exchange flat JSON objects over ZeroMQ. The client sends
bus voltage and the server returns accumulated bus current injections. For example,
you can start the IEEE39 case in the following way:

```sh
cd <build-directory>/examples/Network/CoSim/IEEE39
../CoSimServer IEEE39Grid.solver.json & ../CoSimClient IEEE39Generator.solver.json && wait $!
```

## IEEE39 validation

The IEEE39 case is split at bus 39. `IEEE39Grid` (the server) holds the
network and generators 30 to 38, and `IEEE39Generator` (the client) holds the
bus 39 generator and its control devices. The study applies the bus 16 fault used by the monolithic
[IEEE39 validation](../../PhasorDynamics/Validation/IEEE39/README.md), from
1.0 s to 1.15 s, and exchanges voltage and current every quarter cycle
(`dt_monitor` of 1/240 s) up to 3 s.

Each partition's `reference/*.ref.csv` holds the generator speeds from the
monolithic study (`IEEE39.omega.ref.csv`), cut to the generators and time span
of that partition. `IEEE39CoSimExample` fails if any generator speed differs
from the monolithic solution by more than the `error_tolerance` in the solver
file. The tolerances are about twice the errors measured when they were set
(1.1e-4 for the server, 2.7e-5 for the client). The interface bus voltage is
not compared: it is set by the other peer, so it cannot respond to the fault
until the next exchange.

## ARCADE usage

`CoSimClient` may alternately communicate over the
[ARCADE](https://github.com/sandialabs/ARCADE) semaphore protocol, with
`CoSimServer` communicating over ZeroMQ to the broker. To run ARCADE,
start the `DataBroker` executable from a directory containing an appropriate
`input.json`. Once the broker reports that the external simulator can
start, run the `CoSimServer` first, then the `CoSimClient` with a solver
file that specifies `"transport": "arcade"`.

For instance, if you wanted to start the IEEE 39-bus case using the ARCADE
data broker as an intermediary, you would do the following on a \*nix system:

```
cd <build-directory>/examples/Network/CoSim/IEEE39
# the data broker looks for a file named `input.json`
IEEE39 $ cp IEEE39Arcade.input.json input.json
# launch the data broker in one terminal
IEEE39 $ path/to/DataBroker
# in another terminal, start the server and client
IEEE39 $ ../CoSimServer IEEE39Grid.solver.json & \
         ../CoSimClient IEEE39Generator.arcade.solver.json && \
         wait $!
# wait for it to finish
```
