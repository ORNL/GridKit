# Math functions

Include `<GridKit/CommonMath.hpp>` and use `GridKit::Math`. The
[mathematical reference](../GridKit/CommonMath.md) gives the equations
and plots for these functions.

```{contents} On this page
:local:
:depth: 1
```

## Smooth transitions

```{doxygenfunction} GridKit::Math::sigmoid
```

```{doxygenfunction} GridKit::Math::ramp
```

```{doxygenfunction} GridKit::Math::qramp
```

## Bounds and deadbands

```{doxygenfunction} GridKit::Math::max
```

```{doxygenfunction} GridKit::Math::min
```

```{doxygenfunction} GridKit::Math::clamp
```

```{doxygenfunction} GridKit::Math::deadband1
```

```{doxygenfunction} GridKit::Math::deadband2
```

## Rates and interpolation

```{doxygenfunction} GridKit::Math::slew
```

```{doxygenfunction} GridKit::Math::linseg
```

## Conditions

```{doxygenfunction} GridKit::Math::above
```

```{doxygenfunction} GridKit::Math::below
```

```{doxygenfunction} GridKit::Math::inside
```

```{doxygenfunction} GridKit::Math::outside
```

```{doxygenfunction} GridKit::Math::indicator
```

## Control blocks

```{doxygenfunction} GridKit::Math::antiwindup
```

```{doxygenfunction} GridKit::Math::leadlag
```
