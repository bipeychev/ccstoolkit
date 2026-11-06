#==============================================================================================================================
#-----------------------------------------------------------Imports
#==============================================================================================================================
import numpy as np

#==============================================================================================================================
#-----------------------------------------------------------Global variables
#==============================================================================================================================
_R = 8.314                                                                                                            #[J/K/mol]

#==============================================================================================================================
#-----------------------------------------------------------Main class
#==============================================================================================================================
class SchemeCore():
	#==========================================================================================================================
	#-----------------------------------------------------------Constructor
	#==========================================================================================================================
	def __init__(
		self, 
		components: list[str], 
		stoichiometric_coefficients: list[list[int | float]], 
		rate_law_powers: list[list[int | float]], 
		rate_constants: list[int | float | tuple[int | float,...] | None] = []
	) -> None:
		
		#-----------------------------------------------------------Declare the attributes
		self._n_components: int = None
		self._n_reactions: int = None
		self._components: list[str] = None
		self._stoichiometric_coefficients: list[int | float] = None
		self._rate_law_powers: list[int | float] = None
		self._rate_constants: list[tuple[int | float,...]] = None
		self._rate_constants_T = lambda T: []
		
		#-----------------------------------------------------------Check the input
		self._verify_input(components, stoichiometric_coefficients, rate_law_powers, rate_constants)
			
		#-----------------------------------------------------------Assign input
		self._n_components = len(components)
		self._n_reactions = len(stoichiometric_coefficients)
		self._components = components
		self._stoichiometric_coefficients = np.array(stoichiometric_coefficients)
		self._rate_law_powers = np.array(rate_law_powers)
		self._rate_constants = [self._add_missing_rate_constant_parameters(k) for k in rate_constants]
		if self._rate_constants:
			self._verify_number_of_rate_constants()
		self._update_rate_constants_function()
		
	#==========================================================================================================================
	#-----------------------------------------------------------Properties
	#==========================================================================================================================
	#List should be return as tuples so the user can't change them accidentally 
	#ndarrays should be returned as views with a False writeable flag
	@property
	def n_components(self) -> int:
		return self._n_components
		
	@property
	def n_reactions(self) -> int:
		return self._n_reactions
	
	@property
	def components(self) -> tuple:
		return tuple(self._components)
	
	@property	
	def stoichiometric_coefficients(self) -> np.ndarray:
	
		view = self._stoichiometric_coefficients.view()
		view.flags.writeable = False
		
		return view
	
	@property
	def rate_law_powers(self) -> np.ndarray:
	
		view = self._rate_law_powers.view()
		view.flags.writeable = False
		
		return view
		
	@property
	def rate_constants_parameters(self) -> tuple:
		return tuple(self._rate_constants)
		
	#==========================================================================================================================
	#-----------------------------------------------------------Private methods
	#==========================================================================================================================
	def _verify_input(
		self, 
		components: list[str], 
		stoichiometric_coefficients: list[list[int | float]], 
		rate_law_powers: list[list[int | float]], 
		rate_constants: list[int | float | tuple[int | float,...] | None] = []
	) -> None:
	
		#Check types
		self._verify_type(components, 'components', str)
		self._verify_type(stoichiometric_coefficients, 'stoichiometric_coefficients', (int, float, tuple, list))
		self._verify_type(rate_law_powers, 'rate_law_powers', (int, float, tuple, list))
		
		#Only if rate constants are provided
		if rate_constants:
			self._verify_type(rate_constants, 'rate_constants', (int, float, tuple, list))
		
		#The dimensions of the expected matrices
		n_components = len(components)
		n_reactions = len(stoichiometric_coefficients)
		
		#Check that dimensions match across the input
		if len(rate_law_powers)!=n_reactions:
			raise ValueError(f"The stoichiometric coefficients and rate law powers must have the same dimensions.")
			
		if rate_constants and len(rate_constants)!=n_reactions:
			raise ValueError(f"The stoichiometric coefficients, rate law powers and rate constants must have the same dimensions.")
			
		if (
			not all(len(x)==n_components for x in stoichiometric_coefficients) 
			or 
			not all(len(x)==n_components for x in rate_law_powers)
		):
			raise ValueError(f"Each reaction must have the same number of stoichiometric coefficients and rate law powers as components.")
	
	
	def _verify_type(self, value: list, name: str, expected_type: type | list[type] | tuple[type,...]) -> None:
		#Check if value is a list
		if not isinstance(value, list):
			raise TypeError(f"{name} must be a list.")
		
		#Check if the list is empty
		if not value:
			raise ValueError(f"{name} must not be empty.")
		
		#If expected type is not iterable convert it to a tuple
		expected_type = expected_type if isinstance(expected_type, (tuple,list)) else (expected_type,)
		#Check if expected type has iterable types
		nested = tuple in expected_type or list in expected_type
		#Remove iterable types from expected_type
		expected_type = tuple(x for x in expected_type if x not in (tuple,list))
		
		#Check if there is anything left in expected_type
		if not expected_type:
			raise ValueError(f"expected_type must contain a non-iterable type.")
		
		#For each member of value
		for x in value:
			#Check if x is of type expected_type
			if isinstance(x, expected_type):
				continue
				
			#Else if nested, check if x is iterable, non-empty and all members of x are of expected_type
			elif nested and isinstance(x, (tuple,list)) and x and all(isinstance(y, expected_type) for y in x):
				continue
			
			#Join the expected_types
			type_names = " or ".join(t.__name__ for t in expected_type)
			
			#If we got here, there is something in the flattened value that is not in expected_type
			raise TypeError(
				f"All elements of {name} must be {type_names}" + (f" or non-empty nested lists/tuples of {type_names}." if nested else ".")
			)
	
	def _verify_number_of_rate_constants(self) -> None:
		if len(self._rate_constants)!=self._n_reactions:
			raise ValueError(f"The stoichiometric coefficients, rate law powers and rate constants must have the same dimensions.")
	
	def _add_missing_rate_constant_parameters(self, k: int | float | tuple[int| float,...]) -> tuple[int | float,...]:
		
		#If the rate constant is iteratable
		if isinstance(k, (tuple,list)):
			
			#Check how many parameters are passed
			if 1<=len(k)<=3:
				#Pad with 0
				k_formatted = (*k,*[0]*(3-len(k)))
					
			else:
				#Wrong number of parameters passed
				raise ValueError(f"{ki}. Temperature dependent rate constants must have two or three components.")
			
		else:
			#Add 0 for Ea and T_ref
			k_formatted = (k, 0, 0)
		
		return k_formatted
	
	def _update_rate_constants_function(self) -> None:
		#This list comprehension and if/else run only once
		self._rate_constants_T_funcs = [
			(lambda T, k=k: k[0]*np.exp(-k[1]/_R*(1/T-1/k[2]))) 
			
			if k[2] else 
			
			(lambda T, k=k: k[0]*np.exp(-k[1]/_R/T)) 
			
			if k[1] else 
			
			(lambda T, k=k: k[0])
			
			for k in self._rate_constants
		]

		#This list comprehension runs on every call, but not the if/else
		self._rate_constants_T = lambda T: np.array([f(T) for f in self._rate_constants_T_funcs])
			
	#==========================================================================================================================
	#-----------------------------------------------------------Public methods
	#==========================================================================================================================
	#-----------------------------------------------------------Setter functions
	def set_stoichiometric_coefficient(self, component: str, coefficient: int | float, reaction: int | None = None) -> None:
	
		if reaction==None:
			for reaction in self._stoichiometric_coefficients:
				reaction[self._components.index(component)] = coefficient
			
		elif isinstance(reaction, int):
			self._stoichiometric_coefficients[reaction][self._components.index(component)] = coefficient
				
		else:
			raise ValueError('reaction must be specified as an int.')
		
	def set_rate_law_power(self, component: str, power: int | float, reaction: int) -> None:
		self._rate_law_powers[reaction][self._components.index(component)] = power
		
	def set_rate_constant(self, 
		k: int | float | tuple[int | float,...] | list[int | float | tuple[int | float,...]], 
		reaction: int | None = None
	) -> None:
		
		#If no reaction specified
		if reaction==None and isinstance(k, (list,tuple)):
			if not isinstance(k, (list,tuple)):
				raise TypeError("The rate constants must be a list or tuple.")
				
			#Assign
			self._rate_constants = [self._add_missing_rate_constant_parameters(ki) for ki in k]
			
			#If k was not empty -> check that dimensions match
			if self._rate_constants:
				self._verify_number_of_rate_constants()
				
			#Update
			self._update_rate_constants_function()
			
		#If a reaction is specified
		elif isinstance(reaction, int):
			if not self._rate_constants:
				raise TypeError("The rate constants have not be initialised yet.")
		
			self._rate_constants[reaction] = self._add_missing_rate_constant_parameters(k)
			self._update_rate_constants_function()
				
		else:
			raise ValueError('reaction must be specified as an int.')
		
	#-----------------------------------------------------------Calculations
	def rate_constants(self, T: float) -> np.ndarray:
		return self._rate_constants_T(T) if T is not None else None
		
	def rates(self, c: np.ndarray, k: np.ndarray) -> np.ndarray:
		return k*np.prod(c**self._rate_law_powers,axis=1)
		
		
		
