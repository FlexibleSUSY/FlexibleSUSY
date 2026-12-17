# Python interface to FlexibleSUSY

`flexiblesusy` runs spectrum generators created with FlexibleSUSY from
Python 3 (3.8 or newer).  It needs only the standard library; with numpy
installed, masses and matrices are returned as numpy arrays, and with
matplotlib `res.plot_spectrum()` plots the mass spectrum.

The full documentation is in [doc/python.rst](../doc/python.rst): settings,
results and their conventions, decays, HiggsTools and Lilith, backends,
scans and errors.

## Quick start

Generate and build a model, with `--with-python` for the model's Python
module (needs pybind11 for that interpreter):

    ./createmodel --name=MSSM
    ./configure --with-models=MSSM --with-python=python3
    make

then

    PYTHONPATH=<FlexibleSUSY>/python python3

```python
import flexiblesusy as fs

mssm = fs.Model("MSSM")                       # finds <FlexibleSUSY>/models/MSSM
point = mssm.default_point()                  # models/MSSM/LesHouches.in.MSSM
point = mssm.updated(point, TanBeta=20,
                     decay_settings=fs.DecaySettings(calculate_decays=False))
res = mssm.calculate(point)                   # spectrum only

res.ok, res.problems
res.pole_masses["hh"]                         # 0-based: [m_h1, m_h2]
res.mixings["ZH"], res.parameters["Yu"]
obs = res.observables()                       # calculated on demand
```

## Install into a virtual environment (optional)

    pip install -e <FlexibleSUSY>/python

An editable install keeps pointing at the checkout, so the models are still
found.  Otherwise pass `root=` to `fs.Model` or set `FLEXIBLESUSY_DIR`.

## Tests

    cd <FlexibleSUSY>/python && python3 -m unittest discover -s tests

The tests of a model are skipped unless it is generated and built; the
HiggsTools and Lilith tests also need `HIGGSBOUNDS_DATASET`,
`HIGGSSIGNALS_DATASET` and `LILITH_DATABASE` in the environment.
