#==============================================================================================================================
#-----------------------------------------------------------Imports
#==============================================================================================================================
import warnings
import numpy as np
from scipy.integrate import solve_ivp
from dataclasses import dataclass, field

from ccstoolkit.chemkin.scheme import Scheme
	
#==============================================================================================================================
#-----------------------------------------------------------Main class
#==============================================================================================================================
class _ReactorCore():

	#==========================================================================================================================
	#-----------------------------------------------------------Constructor
	#==========================================================================================================================
	def __init__(
		self, 
		*args,                                 #Everything after args must be passed with a keyword
		volume: int | float | None = None,
		cs_area: int | float | None = None,
		length: int | float | None = None
	) -> None:
		
		#-----------------------------------------------------------Check input type
		self._check_type(volume, (int, float, type(None)), "volume must be an int or float")
		self._check_type(cs_area, (int, float, type(None)), "cs_area must be an int or float")
		self._check_type(length, (int, float, type(None)), "length must be an int or float")
		
		#-----------------------------------------------------------Declare and assign the attributes
		self._type: str = 'NA'
		
		self._volume: int | float | None = volume							#[m^3]
		self._cs_area: int | float | None = cs_area							#[m^2]
		self._length: int | float | None = length							#[m]
		
		self._runs: dict[str, self.Run] = dict()
		
		#-----------------------------------------------------------Calculations
		self._calculate_dimensions()
		
	#==========================================================================================================================
	#-----------------------------------------------------------Properties
	#==========================================================================================================================
	@property	
	def runs(self) -> str:
		return self._runs
		
	@property	
	def volume(self) -> str:
		return self._volume
		
	@volume.setter
	def volume(self, volume: int | float | None) -> None:
	
		self._check_type(volume, (int, float, type(None)), "volume must be an int or float")
		
		self._geometry_change_warning('volume')
		
		self._volume = volume
	
	@property	
	def cs_area(self) -> str:
		return self._cs_area
		
	@cs_area.setter
	def cs_area(self, cs_area: int | float | None) -> None:
	
		self._check_type(cs_area, (int, float, type(None)), "cs_area must be an int or float")
		
		self._geometry_change_warning('cs_area')
		
		self._cs_area = cs_area
		
	@property	
	def length(self) -> str:
		return self._length
		
	@length.setter
	def length(self, length: int | float | None) -> None:
	
		self._check_type(length, (int, float, type(None)), "length must be an int or float")
		
		self._geometry_change_warning('length')
		
		self._length = length
	
	#==========================================================================================================================
	#-----------------------------------------------------------Inner classes
	#==========================================================================================================================
	@dataclass(kw_only=True)
	class Run():
		#object means that it could be a lot of thing including a function
		
		scheme: Scheme
		
		steady_state: bool = False
		
		temperature: object = None												#[K]
		pressure: object = None													#[Pa] 
		density: object = None													#[kg/m^3]
		init_conc: dict[str, object] = field(default_factory=dict)				#[mol/m^3]	#Initial concentrations in the reactor
		_c0: object = None														#[mol/m^3]  #Initial concentrations in the reactor
		
		run_time: int | float | None = None										#[s]
		_k: list[int | float] | list[list[int | float]] | None = None			#[?]
		k: dict[str, float] | None = None										#[s]
		x: list[int | float] | None = None										#[m]
		yields: dict[str, list | np.ndarray] = field(default_factory=dict)		#[mol/m^3] 
		rates: dict[str, list | np.ndarray] = field(default_factory=dict)		#[mol/m^3/s]
		c: dict[str, list | np.ndarray] = field(default_factory=dict)			#[mol/m^3]		#Concentrations
		chi: dict[str, list | np.ndarray] = field(default_factory=dict)			#[-]			#Mole fractions (inert components?)
		
		def __str__(self):
			return "\n".join(
				f'''{name}: {
					{i: (type(j).__name__ if hasattr(j, '__len__') and len(j) > 10 else j) for i,j in value.items()}
					if isinstance(value, dict) else
					(type(value).__name__ if hasattr(value, '__len__') and len(value) > 10 else value)
				}'''
				for name, value in self.__dict__.items()
				if (value is not None) and not (isinstance(value, dict) and not value) and not name.startswith("_") and (name != 'scheme')
			) + f'\n\n{self.scheme}'
	
	#==========================================================================================================================
	#-----------------------------------------------------------Dunder methods
	#==========================================================================================================================
	def __str__(self) -> str:
		text = f"type: {self._type}\n"
		
		for name in {'volume','cs_area','length'}:
			prop = getattr(self, name)
			
			if prop is not None:
				text += f'{name}: {prop}\n'
				
		text += f'runs: {len(self.runs)}'
		
		return text
	
	#==========================================================================================================================
	#-----------------------------------------------------------Private methods
	#==========================================================================================================================
	def _geometry_change_warning(self, par_name: str) -> None:
		warnings.warn(
				f"Changing {par_name} may invalidate the other geometric parameters. Consider recalculating them. "
				"The class provides calc_volume, calc_cross_section, and calc_length methods.",
				UserWarning,
				stacklevel=2
			)
	
	def _calculate_dimensions(self) -> None:
		provided = [i for i in [self._volume,self._cs_area,self._length] if i is not None]
		if len(provided) != 2:
			return
		
		#Calculate volume
		if self.volume is None:
			self._volume = self._cs_area*self._length

		#Calculate cross-section area
		elif self.cs_area is None:
			self._cs_area = self._volume/self._length

		#Calculate length
		elif self.length is None:
			self._length = self._volume/self._cs_area
		
	def _integrate(
		self, 
		sode,						
		int_var_max: int | float,						
		N_reactions: int,
		*args, 
		N_grid: int = 100, 
		**kwargs								
	) -> tuple[list[float], list[list[float]]]:
		
		int_var = np.linspace(0, int_var_max, N_grid)
		iv = np.array([0]*N_reactions)
		sol = solve_ivp(sode, (0, int_var_max), iv, t_eval=int_var, args=args, **kwargs) 
		
		if not sol.success:
			warnings.warn(
				f'''Ivp solver did not terminate successfully. 
				message: {sol.message} 
				Options can be passed as keyword arguments. Refer to the scipy.integrate.solve_ivp docs.''',
				UserWarning,
				stacklevel=2
			)
		
		return sol.t, sol.y
		
	def _check_type(
		self, 
		var: object, 
		type_: type, 
		message: str = '',
		check_callable: bool = False, 
		raise_error: bool = True, 
	) -> bool:
		
		instance = callable(var) if check_callable else isinstance(var, type_)
	
		if raise_error and not instance:
			raise ValueError(message)
		
		return instance
		
	#==========================================================================================================================
	#-----------------------------------------------------------Hooks for subclasses
	#==========================================================================================================================
	def _get_props(self, yields: list[float], int_var: int | float, *args) -> tuple[list[float] | np.ndarray, ...]:
		raise NotImplementedError(
			"_get_props() must be implemented by a subclass. It should return a tuple of the properties of the system at that integration point with the reaction rates vector coming last."
		)
		
	def _sode(self, int_var: int | float, yields: list[float], *args) -> list[float] | np.ndarray: 
		raise NotImplementedError(
			"_sode_time_run() must be implemented by a subclass. It should return the yield change rates in a vector form."
		)
		
	def _before_steady_state_run(self, run_id: str) -> None:
		raise NotImplementedError(
			"_before_steady_state_run() must be implemented by a subclass. Put type checks and necessary input recalculations here."
		)
	
	def _steady_state_run(self, run_id: str, **kwargs) -> np.ndarray:
		raise NotImplementedError(
			"_steady_state_run() must be implemented by a subclass. Put the integration here. Return the output."
		)
	
	def _after_steady_state_run(
		self,
	 	yields: list[list[float]] | np.ndarray,
	 	run_id: str
	 ) -> None:
		raise NotImplementedError(
			"_after_steady_state_run() must be implemented by a subclass. Put cleanup and assign the results here."  
		)
		
	def _before_time_run(self, run_id: str) -> None:
		raise NotImplementedError(
			"_before_time_run() must be implemented by a subclass. Put type checks and necessary input recalculations here."
		)
	
	def _time_run(self, run_id: str, **kwargs) -> tuple[list[float] | np.ndarray, list[float] | np.ndarray]:
		raise NotImplementedError(
			"_time_run() must be implemented by a subclass. Put the integration here. Return the integrated output (t, yields)."
		)
	
	def _after_time_run(
		self,
	 	t: list[int | float] | np.ndarray,
	 	yields: list[list[float]] | np.ndarray,
	 	run_id: str
	 ) -> None:
		raise NotImplementedError(
			"_after_time_run() must be implemented by a subclass. Put cleanup and assign the results here."  
		)
		
	#==========================================================================================================================
	#-----------------------------------------------------------Public methods
	#==========================================================================================================================
	def calc_volume(self) -> None:
		self._check_type(self.cs_area, (int, float), "cs_area must be set")
		self._check_type(self.length, (int, float), "length must be set")

		self.volume = self.cs_area*self.length
		
	def calc_cross_section(self) -> None:
		self._check_type(self.volume, (int, float), "volume must be set")
		self._check_type(self.length, (int, float), "length must be set")

		self.cs_area = self.volume/self.length
		
	def calc_length(self) -> None:
		self._check_type(self.cs_area, (int, float), "cs_area must be set")
		self._check_type(self.volume, (int, float), "volume must be set")

		self.length = self.volume/self.cs_area
		
	def run(self, 
		*args, 
		scheme: Scheme,
		init_conc: dict, 
		run_time: int | float | None = None, 
		temperature: int | float | None = None, 
		steady_state: bool = False, 
		name: str | None = None,
		**kwargs
	) -> None:
		
		#----------------------------------------------------------Setup a Run instance
		run = self.Run(scheme=scheme.copy(),steady_state=steady_state, temperature=temperature, init_conc=init_conc, run_time=run_time)
		
		if not name or name in self.runs:
			name = 1
			while f'run {name}' in self.runs:
				name += 1
			
			name = f'run {name}'
		
		#Save run
		self.runs[name] = run
		
		#----------------------------------------------------------Run
		if steady_state:
			self._before_steady_state_run(name)
			
			yields = self._steady_state_run(name,**kwargs)
			
			self._after_steady_state_run(yields, name)
			
		else: 
			self._before_time_run(name)
			
			t, yields = self._time_run(name,**kwargs)
			
			self._after_time_run(t, yields, name)
			
			return self.runs[name]
		
		
	def remove_run(self, name: str | list[str]) -> None:
	
		if isinstance(name, str):
			self.runs.pop(name, None)
			
		elif isinstance(name, (list, tuple)):
			for name_ in name:
				self.runs.pop(name_, None)
		
		
		
		
		

