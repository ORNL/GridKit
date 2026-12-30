# Transformer Model

`Transformer` represents a bank of $N$ independent cores with two or three
windings per core. Each winding has a resistance, leakage and a share of the
saturable magnetizing branch. Internal quantities use the transformer base.

## Block Diagram

![Two-winding transformer](../../../../../docs/Figures/EMT/Transformer/diagram.png)

## Model Parameters

Symbol | Units | JSON | Description | Note
------ | ----- | ---- | ----------- | ----
$N$ | [-] | `num_cores` | Number of cores | Positive, default 3
$S_\mathrm{b}$ | [VA] | `S` | Bank rating | Positive
$V_k$ | [V] | `V1`, `V2`, `V3` | RMS voltage rating | Positive, omit `V3` for two windings
$f_\mathrm{b}$ | [Hz] | `f` | Rated frequency | Positive
$\mathbf{P}_k$ | [-] | `P1`, `P2`, `P3` | Connection maps | Identity by default
$\tau$ | [p.u.] | `tap` | Off-nominal ratio | Positive, default 1
$R_{12},R_{13},R_{23}$ | [p.u.] | `R`, `R13`, `R23` | Pair short-circuit resistance | Default 0
$X_{12},X_{13},X_{23}$ | [p.u.] | `X`, `X13`, `X23` | Pair short-circuit reactance | Pairs with 3 only for three windings
$I_0$ | [p.u.] | `I0` | Rated no-load current | Greater than $P_0/S_\mathrm{b}$
$P_0$ | [W] | `P0` | Rated no-load loss | Nonnegative, default 0
$\psi_\mathrm{K}$ | [p.u.] | `knee` | Knee flux linkage | Positive, default 1.2
$L_\mathrm{sat}$ | [p.u.] | `Lsat` | Saturated inductance | Positive, below $L_\mathrm{m}$, default $2X_{12}$
$\beta$ | [-] | `split` | Winding 1 share of excitation | In $[0,1]$, default 0.5

Each map has one row per local terminal phase and one column per core.
A column has at most one $+1$ and one $-1$, at least one of the two,
and zeros elsewhere. An omitted end is grounded. For a center-tapped
secondary, use one core and connect `bus2` and `bus3` to the two legs
with `P2` equal to `[[1]]` and `P3` equal to `[[-1]]`.

### Model Derived Parameters

For three cores the rating is line-to-line. The first three phases have
positive sequence and additional phases are neutrals. All windings on a
side use the same voltage base. For other core counts $V_k$ is the RMS
winding voltage. With $W_k$ the resulting RMS voltage across one winding,
$\hat V_k=\sqrt{2} W_k$ and $\hat I_k=2 S_\mathrm{b}/(N\hat V_k)$.

Let $m$ be the winding count and $\omega_\mathrm{b}=2\pi f_\mathrm{b}$.

```math
\begin{aligned}
a_1 &= 1, & a_{k>1} &= \tau, \\
\beta_1 &= \beta, & \beta_{k>1} &= (1-\beta)/(m-1),\\
G_k &= \beta_k P_0/S_\mathrm{b}, &
1/L_\mathrm{m} &= \sqrt{I_0^2-(P_0/S_\mathrm{b})^2},\\
R_1 &= (R_{12}+R_{13}-R_{23})/2, &
R_k &= R_{1k}-R_1 \quad(k>1),\\
L_{1k} &= X_{1k}/\omega_\mathrm{b}, &
L_1 &= (X_{12}+X_{13}-X_{23})/(2\omega_\mathrm{b}).
\end{aligned}
```

Omit all third-winding terms for two windings. Each $R_k$ must be
nonnegative, $X_{12}>0$, and $L_{12}L_{13}>L_1^2$ for three windings.

## Model Ports

Name | Port | Init | Description
---- | ---- | ---- | -----------
`bus1`, `bus2`, `bus3` | Bus | Known | Instantaneous terminal voltages [V] and injected currents [A]. Use `bus3` only with `V3`

## Model Variables

Each core has differential series currents $i_{12},i_{13}$ and flux
linkages $\psi_k$, and algebraic winding currents $i_{\mathrm{w}k}$,
all in per unit. External variables are the bus phase voltages $\mathbf v_k$.

## Model Equations

For each core let $u_k$ be the corresponding entry of
$\mathbf P_k^\top\mathbf v_k/\hat V_k$. The series currents entering
the nodes are $(s_1,s_2,s_3)=(i_{12}+i_{13},-i_{12},-i_{13})$.
With $r$ the [ramp](../../../../CommonMath.md) function,

```math
\begin{aligned}
e_k &= a_k (u_k-R_k i_{\mathrm{w}k}),\\
M(\psi) &= \frac{\psi}{L_\mathrm{m}}+
\left(\frac{1}{L_\mathrm{sat}}-\frac{1}{L_\mathrm{m}}\right)
[r(\psi-\psi_\mathrm{K})-r(-\psi-\psi_\mathrm{K})],\\
0 &= -L_{12}\dot i_{12}-L_1\dot i_{13}+e_1-e_2,\\
0 &= -L_1\dot i_{12}-L_{13}\dot i_{13}+e_1-e_3,\\
0 &= -\dot\psi_k/\omega_\mathrm{b}+e_k,\\
0 &= -i_{\mathrm{w}k}+a_k(s_k+\beta_k M(\psi_k)+G_k e_k),\\
\Delta\mathbf i_k^\mathrm{bus} &+= -\hat I_k\mathbf P_k\mathbf i_{\mathrm{w}k}.
\end{aligned}
```

## Initialization

The state supplies `i12` and, with three windings, `i13`. Solve each
core independently. For $p=j\omega/\omega_\mathrm{b}$ use

```math
\begin{aligned}
Y_k &\leftarrow G_k+\beta_k/(pL_\mathrm{m}),\\
e_k &\leftarrow a_k(u_k-a_kR_k s_k)/(1+a_k^2R_kY_k),\\
\psi_k &\leftarrow e_k/p,\\
i_{\mathrm{w}k} &\leftarrow a_k(s_k+Y_k e_k).
\end{aligned}
```

At DC use $Y_k=G_k$ and zero flux. Check the leakage equations
with $\mathrm{d}/\mathrm{d}t=j\omega$. Excited windings must start below the knee.

## Monitors

Monitor | Units | Description
------- | ----- | -----------
`i12`, `i13` | [p.u.] | Series currents on the transformer base
`psi1`, `psi2`, `psi3` | [p.u.] | Flux linkages
`e1`, `e2`, `e3` | [p.u.] | Node voltages
`im1`, `im2`, `im3` | [p.u.] | Exciting currents $(i_{\mathrm{w}k}/a_k-s_k)S_\mathrm{b}/S_\mathrm{sys}$
`iw1`, `iw2`, `iw3` | [p.u.] | Winding currents $i_{\mathrm{w}k} S_\mathrm{b}/S_\mathrm{sys}$
