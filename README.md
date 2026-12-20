# Black Hole Visualizer

**[Live Interactive Demo](https://gabrieliam42.github.io/Black-Hole_Visualizer/)**

Black Hole Visualizer is an interactive browser visualization of a spinning black hole and its accretion disc. For every pixel it traces a light ray backward through Kerr spacetime on the GPU, which produces the black hole shadow, the light rings, gravitationally lensed stars, and the disc's redshift and Doppler brightening.

The whole application is one file, [index.html](index.html). It has no dependencies, no build step, and loads nothing from the network. A separate script, [physics_check.py](physics_check.py), tests the physics against known results.

## Run it

Open [index.html](index.html) in a browser that supports WebGL 2. No local server is needed.

If rendering is slow, lower **Resolution** first, then **Lensing Accuracy**. The highest settings are demanding: if the graphics driver resets, the page says so, and you can reload it and choose a lower quality.

## Controls

| Input | Action |
| --- | --- |
| Drag | Orbit the camera |
| Scroll wheel or two-finger pinch | Change camera distance |
| `Space` | Pause or resume the animation |
| `O` | Toggle automatic orbit |
| `H` | Hide or show all overlays |
| `R` | Reset the camera and all settings |

When a button, checkbox, or the **More controls** heading has keyboard focus, `Space` activates that control instead.

### Panel settings

The settings panel hides itself once, 8 seconds after the page opens. Select **Show Controls** to bring it back; it then stays open until you hide it. Using the panel during the first 8 seconds also keeps it open.

| Setting | Range | Default | Effect |
| --- | --- | --- | --- |
| Black Hole Spin | 0 to 0.998 | 0.7 | Spin `a/M`; also sets the disc's inner edge |
| Tilt Up/Down | -90° to 90° | 0° | Tips the disc toward or away from you; positive values show more of its top, negative values its underside |
| Tilt Left/Right | -90° to 90° | 0° | Leans the disc sideways on screen; positive values lean it to the right |
| Disk Puffiness | 0 to 5 | 0.5 | Thickness of the gas near the inner edge |
| Gas Turbulence | 0 to 4 | 4 | Distortion of the gas streaks |
| Lensing Accuracy | 0.1 to 3 | 0.7 | Higher values take smaller integration steps |
| Star Size | 0.1 to 10 | 1.2 | Size of the background stars |
| Resolution | 5k to 2.2M pixels | 900k (High) | Rendered pixels, scaled to fit the window; **Higher** is 1920 × 1080 in a 16:9 window |
| Smooth Pixels | on or off | off | Blends rendered pixels instead of showing blocks |
| Space-Time Grid | on or off | off | Shows a blue 3D grid, a cube of lines around the black hole that bend toward it |
| Grid Lines | 3 to 13 | 5 | Lines along each side of the grid cube; has an effect only while the grid is on |
| Sim Speed | 0 to 10 | 1 | Speed of the gas flow |
| Travel Speed | 0 to 5 | 1 | How fast the stars and the grid stream past the black hole; 0 stops them |
| Cinematic | 0 to 100% | 30% | Overall strength of the lens effects |
| Bloom Threshold | 0.1 to 5 | 0.1 | Brightness above which light glows |
| Bloom Strength | 0 to 3 | 0 | Strength of the round glow |
| Flare Strength | 0 to 5 | 1.5 | Strength of the horizontal flare |
| Aberration | 0 to 3 | 1 | Color fringing toward the corners |

**More controls** adds:

| Setting | Range | Default | Effect |
| --- | --- | --- | --- |
| Auto orbit | on or off | off | Moves the camera around the black hole |
| Orbit Speed | 0 to 3 | 0.6 | Speed of the automatic orbit |
| Camera Distance | 1 to 60 | 30 | Multiples of the prograde photon orbit radius |
| Field of View | 15° to 90° | 31° | Vertical field of view |
| Disk Outer Radius | 7 to 24 | 14 | Outer edge of the disc, in units of `M` |
| Disk Temperature | 4000 to 15000 K | 9000 K | Peak temperature used for the disc color |
| Disk Brightness | 0.2 to 4 | 1 | Brightness of the disc |
| Exposure | 0.2 to 3 | 0.9 | Exposure before tone mapping |

It also shows a readout of the camera radius, photon orbit, innermost stable circular orbit (ISCO), horizon, spin, and render size.

## How it works

All quantities use units with `G = c = M = 1`.

**Light paths.** The scene shader uses ingoing Kerr-Schild Cartesian coordinates, which stay regular at the horizon. The camera is a zero-angular-momentum observer (ZAMO). Each ray is a null geodesic, integrated backward in time with fourth-order Runge-Kutta and steps that shrink near the black hole. Rays that fall inward past the prograde photon orbit count as captured and form the shadow. Rays that escape pick up the procedural star field.

**Accretion disc.** The gas follows prograde circular Keplerian orbits between the ISCO and the outer radius. Its temperature follows a simplified profile modeled on Novikov-Thorne. The combined gravitational and Doppler shift `g` changes the color, and brightness scales with `g^4`. The streaks are procedural noise carried along by the orbital motion.

**Travel.** The black hole stays in the center and appears to move to the right, because the star field streams past it from right to left, by 3° per second at the default speed. Starlight bends as it passes, so stars curve around the black hole. Very close to it, inside the Einstein ring, their images drift the opposite way.

**Space-time grid.** The optional grid is a cube of lines with more lines inside it; **Grid Lines** sets how many. It always encloses the disc. Every line is pulled toward the black hole, and lines that would pass very close fall into it. The grid is traced along the same bent light paths as everything else. Its inner lines stream through the cube with the travel effect, and the cube tilts with the disc. Zoom out to see the whole cube.

**Lens effects.** A second pass adds chromatic aberration, bloom, an anamorphic flare, a vignette, and ACES-style tone mapping.

**Moving and still views.** While anything moves, the shader uses a smaller step budget to stay responsive. When the view is still, for example when paused, it uses a larger budget and averages up to 64 slightly shifted samples. It then stops rendering until something changes. The counter at the bottom left shows the frame rate or the sample count.

### Limitations

- The light paths follow the Kerr metric, but the gas is an artistic model, not a fluid simulation.
- The space-time grid is an illustration of gravity's pull, not a solution of the Kerr metric.
- The travel effect turns the distant star field. It does not simulate real motion through space, such as the Doppler shift it would cause.
- At very high spin, some rays close to the shadow edge can run out of steps while the view is moving and appear black. Pausing gives them a larger budget.
- Without the [`EXT_color_buffer_float`](https://developer.mozilla.org/en-US/docs/Web/API/EXT_color_buffer_float) extension, the page falls back to 8-bit color. Highlights clip, still views use one sample, and the counter shows `LDR fallback`.

## Physics checks

[physics_check.py](physics_check.py) is a CPU reference for the equations in the shader. It uses only the Python standard library and needs Python 3.8 or later; it has been tested with Python 3.12. From the project directory, run:

```powershell
python physics_check.py
```

The script takes a few seconds, prints `PASS` or `FAIL` for each check, and exits with status `0` if everything passes or `1` if anything fails.

| Check | What it verifies |
| --- | --- |
| 1, 1b | Metric derivatives against finite differences, and the shader's optimized ray equations against the direct form |
| 2 | Normalization of the camera's velocity and orthonormal axes |
| 3 | Conservation of the null constraint and axial angular momentum along rays |
| 4 | Critical impact parameters: `3√3` at zero spin, `2` and `7` at maximum spin |
| 5 | Redshift of disc light seen from the axis at zero spin |
| 6 | Normalization of the disc's orbital velocity at several spins |
| 7 | The shader's capture rule against a finer trace of 250 rays |
| 8 | The shader's step budget near the shadow edge |

The script does not run the shader. Check GLSL compilation, GPU precision, controls, and image output in a browser.

## Project files

| File | Purpose |
| --- | --- |
| [index.html](index.html) | The application: page, styles, JavaScript, and GLSL shaders |
| [physics_check.py](physics_check.py) | Physics tests |

## Licensing

The MIT notice at the end of [index.html](index.html) covers the adapted portions of the controls, gas textures, and lens effects.
