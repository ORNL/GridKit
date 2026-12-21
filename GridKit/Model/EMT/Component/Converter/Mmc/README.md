# Mmc Model

`Mmc` represents a three-phase modular multilevel converter with six
half-bridge arms. Set `Csm` to zero for the fixed-voltage reduction or
supply a positive capacitance to integrate arm and cell dynamics.
The number of cells sets the layout, so the component uses dependency
tracking for the Jacobian.

## Model Ports

Port | Type | Units | Description
---- | ---- | ----- | -----------
`bus` | Bus | V | AC phases a, b, c
`vpos`, `vneg` | Bus | V | Positive and negative DC rails
`theta`, `mdq` | Input | rad, – | Frame angle and modulation from [CurrentControl](../../Controller/CurrentControl/README.md)
`ppv`, `pess` | Input | p.u. | Total PV and storage orders on the system base, positive toward the converter

## Model Parameters

JSON | Units | Description
---- | ----- | -----------
`Nnormal`, `Npv`, `Ness` | – | Positive cell counts per arm, total $N$
`Vsm`, `Csm` | V, F | Rated voltage and capacitance per cell
`Rs`, `Ls` | Ω, H | Grid connection per phase
`Ro`, `Lo` | Ω, H | Arm impedance
`Tmeas` | s | Time constant of the `vdq` measurement, zero for direct feedthrough

The dynamic model also uses the following parameters.

JSON | Units | Description
---- | ----- | -----------
`grouped` | – | One state set per identical cell type and arm when true (default)
`Kcirc`, `Ke`, `Kb` | Ω, A/V, – | Circulating current, energy and cell balancing gains
`Kbal` | A/V | Fundamental circulating current gain for cell balancing, zero disables it
`Vpv`, `Vess`, `Ress` | V, V, Ω | PV voltage reference and storage Thévenin equivalent
`Cdc`, `Ldc` | F, H | Input capacitance and DC–DC inductance per active cell
`Kpv`, `Kdc` | S, Ω | PV voltage and inner current gains
`Tv`, `Ti` | s | Outer and inner PI reset times
`pwm` | – | [Single-leg modulation](../../../Operators/Modulation/PWM/README.md) with `injection = false`

## Model Equations

For phase current $i$ injected into the grid, upper and lower arm drops
$u,l$ and rail potentials $v_+,v_-$,

```math
(L_s+L_o/2)\dot i=(v_++v_-+l-u)/2-v_\mathrm{bus}-(R_s+R_o/2)i.
```

The fixed-voltage model uses $u,l=NV_\mathrm{sm}(1\mp m)/2$ with
smoothly limited fractions. The phase command $m$ is the inverse Park
transform of `mdq`. For balanced currents the upper rail supplies
$\sum (l-u)i/2-P_\mathrm{pv}-P_\mathrm{ess}$. This closure requires an
energized link and omits internal energy storage.

With dynamic cells, `ic` and `i` give the six arm currents
$i_u=i_c+i/2$, $i_l=i_c-i/2$. The upper rail supplies $\sum i_u$ and
the lower rail receives $\sum i_l$. Each arm uses its actual cell voltages.

```math
\begin{aligned}
2L_o\dot i_c &= v_+-v_- -u-l-2R_o i_c,\\
v_\mathrm{arm} &= \sum_j s_j v_j, &
C_\mathrm{sm}\dot v_j &= s_j i_\mathrm{arm}+i_{\mathrm{dc},j}.
\end{aligned}
```

The common arm voltage regulates circulating current from power feedforward
and mean and differential arm voltage errors. Each arm solves for a common
insertion `n` to match its requested voltage. Apply the map
$x \mapsto x+x(1-x)\tanh[b(\bar v-v_j)]$ twice starting at $x=n$.
Each pass preserves $[0,1]$. The gain $b$ reverses smoothly with arm
current to favor low cells when charging and high cells when discharging.

When PV and storage exchange power, each leg also tracks a fundamental
current in quadrature with its modulation. Arm inductance feedforward
compensates the sinusoidal voltage drop. For $N$ cells per arm,
$\epsilon=10^{-3}V_\mathrm{sm}$ and $I_b=S_b/(NV_\mathrm{sm})$, the
amplitude `ibal` follows the within-arm voltage spread with a one-cycle
time constant.

```math
\begin{aligned}
\sigma &= \sqrt{\epsilon^2 + \frac{1}{6N}\sum_{a,j}(v_{aj}-\bar v_a)^2}-\epsilon,\\
\dot i_\mathrm{bal} &= f_b\left[I_b\tanh(K_\mathrm{bal}\sigma/I_b)-i_\mathrm{bal}\right].
\end{aligned}
```

Normal cells have zero local supply. PV cells use a current source at the
specified operating point and a voltage PI. Storage cells use a power PI.
Both drive an inner current PI and a nonisolated leg. For upper switching
function $s$, the inductor sees $v_\mathrm{low}-s v_j$ and supplies
$i_{\mathrm{dc},j}=s i_L$.

## Initialization

Supply `i` as balanced peak phasors and `theta`, `mdq`, `ppv` and
`pess` as real values. Start each cell at `Vsm` and `ibal` at zero.
The operating point fixes
the circulating and supply currents. Instantaneous arm voltages and
currents set the initial derivatives. Arms are ordered upper then lower
per phase, with PV, storage and normal cells in each arm. Grouping assumes
identical initial conditions, devices, orders and carriers within a group.
