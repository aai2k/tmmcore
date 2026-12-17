# Python examples

Each program shows its inputs, the calculation and the plot it produces. Start with a single layer, or choose the measurement you want to reproduce.

| Example | What to look for |
|---|---|
| [A quarter-wave layer on glass](python-examples/01_quarter_wave.py) | Reflectance at the design wavelength |
| [Antireflection spectrum](python-examples/02_ar_spectrum.py) | The two minima of a three-layer coating |
| [A laser window](python-examples/03_v_coat.py) | A two-layer V-coat at 1064 nm |
| [Broadband optimization](python-examples/04_bbar_optimize.py) | How the thickness Jacobian guides refinement |
| [A silver mirror at 45°](python-examples/05_silver_mirror.py) | The difference between s and p |
| [A tilted filter](python-examples/06_tilted_filter.py) | The shift of the transmission peak with angle |
| [Monitoring a mirror](python-examples/07_monitoring.py) | The signal as each layer grows |
| [Thickness errors](python-examples/08_thickness_errors.py) | How thickness changes affect reflectance |

## Run a program

Download a script from [python/examples](https://github.com/aai2k/tmmcore/tree/main/python/examples) and run it in the directory where you saved it.

```bash
python -m pip install tmmcore matplotlib scipy
python 03_v_coat.py
```

The `# %%` lines split each script into cells for Spyder, VS Code with its Jupyter extension, or Jupyter with Jupytext.
