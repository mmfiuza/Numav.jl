Plots a 3D graph of the pressure field for all space and frequncies.

| Positional arguments | Type | Description |
|:--|:--|:--|
| `file_path` | `String` | Result file path (`.h5`). |
| **Keyword arguments** | | |
| `quantity` | `Symbol` | What is plotted from the complex sound pressure: `:magnitude` (amplitude, Pa), `:rms` (RMS value, Pa), `:spl` (sound pressure level, dB ref. 20 μPa), `:real` (real part, Pa), `:imaginary` (imaginary part, Pa) or `:phase` (rad). Defaults to `:magnitude`. |
| `colormap` | `Symbol` | Colors used for the scale. Available options are listed [here](https://docs.makie.org/dev/explanations/colors). Defaults to `:rainbow1`. |
| `theme` | `Symbol` | Color theme of the window: `:light`, `:dark`, or `:auto` to follow the operating system's dark mode setting (falls back to light when it cannot be detected). Defaults to `:auto`. |

---
# Examples

> ```julia
> plot_pressure_field("result.h5")
> plot_pressure_field("result.h5", quantity=:spl, theme=:dark)
> ```

!!! warning
    This function is not accurate for second order elements. The graph shown does not account for the non-vertex nodes.
