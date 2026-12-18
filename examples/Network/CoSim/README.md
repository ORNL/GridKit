# Phasor dynamics co-simulation

The client and server exchange flat JSON objects over ZeroMQ. The client sends
bus voltage and the server returns accumulated bus current injections. For example,
you can start the IEEE39 case in the following way:

```sh
cd <build-directory>/examples/Network/CoSim/IEEE39
../CoSimServer IEEE39Grid.solver.json & ../CoSimClient IEEE39Generator.solver.json && wait $!
```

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
