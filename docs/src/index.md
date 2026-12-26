# ASL.jl

Pure-Julia aerospace scientific computing, 6-DOF flight dynamics, GNC synthesis, uncertainty quantification, and FMI 2.0 / C99 real-time deployment library.

## Quickstart

```julia
using ASL

f16 = f16_benchmark_model()
tr = trim_aircraft(f16, TrimCondition(airspeed=150.0, altitude=3000.0, gamma=0.0))
lin = linearize_aircraft(f16, tr)
modes = analyze_modes(lin)
```

## Documentation Sections

- [API Reference](api.md)
