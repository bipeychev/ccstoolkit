\# chemkin
.
├── __init__.py													✔
├── optimization
│   ├── __init__.py
│   ├── arrhenius_fitting.py
│   ├── fitting.py
│   ├── optimise.py
│   └── rc_fitting.py
├── reactors
│   ├── __init__.py												✔
│   ├── reactor.py												✔
│   ├── _reactor_core.py										✔*0.9
│   ├── _reactor_continous.py
│   ├── _reactor_utils.py
│   └── reactor_types
│       ├── __init__.py											✔
│       ├── batch.py											✔/2
│       ├── cstr.py
│       ├── pfr_poly_T.py
│       └── pfr.py
├── README.md
├── parse_input.py												✔/2
├── reaction.py													✔
├── scheme_core.py												✔
└── scheme.py													✔

# Notes

- to run an example from root: 'PYTHONPATH=. python3 examples/chemkin/example_scheme/example.py'

- k0*np.exp(-Ea/R/T), k0*np.exp(-Ea/R*(1/T-1/T_ref))

- _sode might have to fork into two things for e.g. PFRpolyT to have a steady state and non-steady state option

# TODO general

- The minimum supported python function should work with type hints and walrus (3.10?)

- Move all the regex patterns in one file

- Move R=8.31415 in common to be shared by the entire package

- The is a lot of isinstance -> raise TypeError. _ReactorCore has a _check_type method. Move it in a separate mixin to be used by the other classes as well (Reaction, Scheme).

- Should scheme be called mechanism?!

# TODO Reaction

- Add an 'add_component' option (also to Scheme) - use case:

dxi/dt = k*[A]*[B]^2/(24.56-[C]); [Y] = (24.56-[C]) -> dxi/dt = k*[A]*[B]^2*[Y]^(-1) | d[Y]/dt = -d[C]/dt -> nu_Y = -nu_C (on all reaction in scheme)

What if dxi/dt = k*[A]*[B]^2/(24.56-[C]*[D])? ¯\_(ツ)_/¯

- #Add some sort of warning when there are negative powers!

# TODO Scheme

- Add the Digraph thing

- Add a 'set_constant' option (alternative to scheme.set_stoichiometric_coefficient('O2',0))

- Add an 'add_inert' option for components that cannot be inferred from the reactions use case: 

so that reactor can calculate the chi correctly. -> Maybe just add_inert to Reactor and use it for chi calcs, etc. <- better

# TODO parse_input

- Allow reversible reactions?

- How do you separate the runs?

- How do you mark constant concentrations? (<-> also allowed?)

- There is repeated logic to be abstracted

# TODO _ReactorCore

- Add the steady state - How do you solve that in a general case? Do i have to add mass balances?

- Add print and save options

- Should scheme be part of Run?

- Runs should in some way let you set components to constant (so you do not have to do it beforehand/wont apply to the original scheme)



A python library for simulating reaction schemes and fitting kinetic parameters

