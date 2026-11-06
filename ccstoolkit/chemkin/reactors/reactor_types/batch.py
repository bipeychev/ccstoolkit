#==============================================================================================================================
#-----------------------------------------------------------Imports
#==============================================================================================================================
import warnings
import numpy as np
from scipy.optimize import minimize

from ccstoolkit.chemkin.scheme import Scheme
from ccstoolkit.chemkin.reactors._reactor_core import _ReactorCore

#==============================================================================================================================
#-----------------------------------------------------------Classes
#==============================================================================================================================
class Batch(_ReactorCore):

	#==========================================================================================================================
	#-----------------------------------------------------------Constructor
	#==========================================================================================================================
	def __init__(self,*args,**kwargs) -> None:
		super().__init__(*args,**kwargs)
		
		self._type: str = 'Batch'
	
	#==========================================================================================================================
	#-----------------------------------------------------------Private methods
	#==========================================================================================================================	
	def _get_props(self, yields: list[float], t: int | float, *args) -> tuple[np.ndarray, np.ndarray]:
		c0, k, nu, rlp = args
	
		c = c0 + yields @ nu																#[mol/m^3]
		
		c = np.where(c > 0, c, 0)															#[mol/m^3]
		
		#Version 1
		#c = np.where(c == 0, 1e-300, c)													#[mol/m^3]
		#r = k*np.exp(rlp @ np.log(c))														#[mol/m^3/s]
		
		#Version 2
		r = k*np.prod(c**rlp, axis=1)														#[mol/m^3/s]
		
		#Bench mark gives the same times for v1 and v2 called through reactor.run(). 
		#Test them more extensively with different sized systems and without the overhead (directly reactor._get_props()).
		
		return c, r
		
	def _sode(self, t: int | float, yields: list[float], *args) -> np.ndarray: 
		return self._get_props(yields,t,*args)[-1]
		
	def _before_steady_state_run(self, run_id: str) -> None:
		
		run = self.runs[run_id]
		
		#-----------------------------------------------------------Checks types
		self._check_type(run.scheme, Scheme, "An instance of chemkin.Scheme must be provided to run the batch reactor.")
		
		self._check_type(run.init_conc, dict, "Initial concentrations must be a dictionary.")
		
		#-----------------------------------------------------------Check if there is any point in running
		run._c0 = np.array([run.init_conc[component] if component in run.init_conc else 0 for component in run.scheme.components])
		
		if not any(run._c0):
			raise ValueError("All initial concentrations are zero.")
		
		#-----------------------------------------------------------Check if the rate constants can be calculated
		if run.scheme._temperature_dependent:
		
			self._check_type(run.temperature, (int, float), "For a run with temperature dependent rate constants, a temperature must be provided as a number.")		
			
			temperature = run.temperature
			
		else:
		
			temperature = 300
			
		#-----------------------------------------------------------Calculate rate constants
		run._k = run.scheme.rate_constants(temperature)
		
		run.k = {i: j for i,j in zip(run.scheme.reaction_IDs, run._k)}
	
	def _steady_state_run(self, run_id: str, **kwargs) -> np.ndarray:
		
		raise NotImplementedError("Steady state is not implemented yet. Come back later.")
		
		run = self.runs[run_id] 
		
		iv = np.array([0]*run.scheme.n_reactions)
		
		sol = minimize(lambda x: 0, x0=iv, method='Nelder-Mead', tol=1e-12, options={'fatol': 1e-12, 'xatol': 1e-12}, **kwargs)
		
		if not sol.success:
			warnings.warn(
				f'''Minimize did not terminate successfully. 
				message: {sol.message} 
				Options can be passed as keyword arguments. Refer to the scipy.optimize.minimize docs.''',
				UserWarning,
				stacklevel=2
			)
		
		return sol.x
	
	def _after_steady_state_run(
		self,
	 	yields: list[list[float]] | np.ndarray,
	 	run_id: str
	 ) -> None:
	 	
		run = self.runs[run_id]
		
		#-----------------------------------------------------------Calculate
		c, rates = self._get_props(yields, 0, run._c0, run._k, run.scheme.stoichiometric_coefficients, run.scheme.rate_law_powers)
		
		chi = [c_/np.sum(c) for c_ in c]
		
		#-----------------------------------------------------------Save
		run.yields = {id_: yield_ for yield_, id_ in zip(yields,run.scheme.reaction_IDs)}
		
		run.c = {component: c_ for c_, component in zip(c,run.scheme.components)}
		
		run.chi = {component: chi_ for chi_, component in zip(chi,run.scheme.components)}
		
	def _before_time_run(self, run_id: str) -> None:
	
		self._before_steady_state_run(run_id)
		
		run = self.runs[run_id]
		
		self._check_type(run.run_time, (int, float), "The run time must be a number.")
	
	def _time_run(self, run_id: str, **kwargs) -> tuple[list | np.ndarray, list | np.ndarray]:
	
		run = self.runs[run_id]
		
		kwargs_default = {'rtol': 1e-8, 'atol': 1e-12, 'method': "BDF"}
		
		t, yields = self._integrate(
			self._sode, 
			run.run_time, 
			run.scheme.n_reactions, 
			run._c0, 
			run._k, 
			run.scheme.stoichiometric_coefficients, 
			run.scheme.rate_law_powers, 
			**(kwargs_default | kwargs)
		)
		
		return t, yields
		
	def _after_time_run(
		self, 
		t: list[int | float] | np.ndarray, 
		yields: list[list[float]] | np.ndarray,
		run_id: str
	) -> None:
	
		run = self.runs[run_id]
	
		#-----------------------------------------------------------Calculate
		c, rates = zip(*[
			self._get_props(
				yield_, t_, run._c0, run._k, run.scheme.stoichiometric_coefficients, run.scheme.rate_law_powers
			) for yield_, t_ in zip(yields.T,t)
		])
		
		c, rates = np.array(c), np.array(rates) 
		
		chi = np.array([[c_/np.sum(concentrations) for c_ in concentrations] for concentrations in c])
		
		#-----------------------------------------------------------Save
		run.time = t
		
		run.yields = {id_: yield_ for yield_, id_ in zip(yields,run.scheme.reaction_IDs)}
		
		run.rates = {id_: rate for rate, id_ in zip(rates.T,run.scheme.reaction_IDs)}
		
		run.c = {component: c_ for c_, component in zip(c.T,run.scheme.components)}
		
		run.chi = {component: chi_ for chi_, component in zip(chi.T,run.scheme.components)}


