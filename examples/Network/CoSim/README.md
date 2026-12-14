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
start the `DataBroker` executable in a directory containing an appropriate
`input.json`. Once the broker reports that the external simulator can start,
run the server first, then the client with a solver file that specifies
`"transport": "arcade"`.
