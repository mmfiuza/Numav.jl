Plots a 3D graph of the pressure field for all space and frequncies.

| Positional arguments | Type | Description |
|:--|:--|:--|
| `file_path` | `String` | Result file path (`.h5`). |
| **Keyword arguments** | | |
| `quantity` | `Numav.Option` | What is plotted from the complex sound pressure: `Magnitude` (amplitude, Pa), `RMS` (RMS value, Pa), `SPL` (sound pressure level, dB ref. 20 μPa), `RealPart` (real part, Pa), `ImaginaryPart` (imaginary part, Pa) or `Phase` (rad). Defaults to `Magnitude`. |
| `colormap` | `Symbol` | Colors used for the scale. Available options are listed [here](https://docs.makie.org/dev/explanations/colors). Defaults to `:rainbow1`. |
| `theme` | `Numav.Option` | Color theme of the window: `Light`, `Dark`, or `Automatic` to follow the operating system's dark mode setting (falls back to light when it cannot be detected). Defaults to `Automatic`. |

---
# Examples

> ```julia
> plot_pressure_field("result.h5")
> plot_pressure_field("result.h5", quantity=SPL, theme=Dark)
> ```

!!! warning
    This function is not accurate for second order elements. The graph shown does not account for the non-vertex nodes.
