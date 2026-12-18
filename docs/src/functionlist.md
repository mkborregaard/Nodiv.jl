# List of functions

```@docs
Nodiv
```

```@index
```

## Deprecated names

These names still work, with a deprecation warning, and will be removed in a
future release.

| Deprecated | Use instead |
|:-----------|:------------|
| `calculate_SOS` | [`sos`](@ref) |
| `calculate_GND` | [`gnd`](@ref) |
| `calculate_GND_rms`, `gnd_rms` | [`sos_rms`](@ref) |
| `calculate_GND_spatial`, `gnd_spatial` | [`sos_sd`](@ref) |
| `node_based_analysis` | [`node_analysis`](@ref) |
| `sos_distances(assemblage, tree, nodes)` | [`sos_distances`](@ref)`(res, nodes)` |

`calculate_GND_rms` and `calculate_GND_spatial` count the occupied cells where
the null model cannot vary as SOS = 0; `sos_rms` and `sos_sd` leave them out.
The old value is `sqrt(varying) * sos_rms(sims)`.
