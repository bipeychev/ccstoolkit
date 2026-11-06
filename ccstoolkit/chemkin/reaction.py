#==============================================================================================================================
#-----------------------------------------------------------Imports
#==============================================================================================================================
import re
import numpy as np

#==============================================================================================================================
#-----------------------------------------------------------Global variables
#==============================================================================================================================
_R = 8.314                                                                                                            #[J/K/mol]

_pattern_reaction = r'\s*(\d+(?:\.\d+|/\d+)?)?\s*([^+]+?)\s*(?:\+|$)'
_pattern_rate_law = r'\[([^\]]+)\](?:(?:\^|\*\*)\(?([^*\[\]()]+)\)?)?'

#==============================================================================================================================
#-----------------------------------------------------------Main class
#==============================================================================================================================
class Reaction():
	#==========================================================================================================================
	#-----------------------------------------------------------Constructor
	#==========================================================================================================================
	def __init__(
		self,
		reaction: str,
		*args,                            #Putting args here ensures that rate_law and rate_constant can only be set by keyword
		rate_law: str = '',
		rate_constant: int | float | tuple[int | float,...] = 1
	) -> None:
		
		#-----------------------------------------------------------Declare the attributes
		self._reaction: str = None
		self._components: list[str] = None
		self._n_components: int = None
		self._stoichiometric_coefficients: list[int | float] = None
		self._rate_law: str = None 
		self._rate_law_powers: list[int | float] = None
		self._rate_constant_parameters: tuple[int | float,...] = None
		self._temperature_dependent: bool = False
		
		#-----------------------------------------------------------Check input type
		if not isinstance(reaction,str):
			raise TypeError("Reaction must be of type string.")
			
		if not isinstance(rate_law,str):
			raise TypeError("Rate law must be of type string.")
		
		#-----------------------------------------------------------Assign input
		self._update_reaction(reaction)
		if rate_law:
			self._update_rate_law(rate_law)
		self.rate_constant_parameters = rate_constant  #This calls the setter function
		
	#==========================================================================================================================
	#-----------------------------------------------------------Properties
	#==========================================================================================================================
	#List should be return as tuples so the user can't change them accidentally 
	@property	
	def reaction(self) -> str:
		return self._reaction
		
	@property	
	def rate_law(self) -> str:
		return self._rate_law
		
	@rate_law.setter
	def rate_law(self, rate_law: str) -> None:
		self.set_rate_law(rate_law)
		
	@property
	def components(self) -> tuple:
		return self._to_tuple(self._components)
		
	@property	
	def stoichiometric_coefficients(self) -> tuple:
		return self._to_tuple(self._stoichiometric_coefficients)
		
	@property	
	def rate_law_powers(self) -> tuple:
		return self._to_tuple(self._rate_law_powers)
		
	@property
	def rate_constant_parameters(self) -> tuple:
		return self._to_tuple(self._rate_constant_parameters)
		
	@rate_constant_parameters.setter
	def rate_constant_parameters(self, parameters: int | float | tuple[int | float,...]) -> None:
		self.set_rate_constant_parameters(parameters)
		
	@property
	def rate_constant_equation(self) -> str:
		k0, Ea, Tref = self._rate_constant_parameters
		return f'{k0}' + (f'*exp({-Ea}/R' + (f'*(1/T-1/{Tref}))' if Tref else '/T)') if Ea else '')
		
	#==========================================================================================================================
	#-----------------------------------------------------------Dunder methods
	#==========================================================================================================================
	def __str__(self) -> str:
		return self._reaction if self._reaction else ''
		
	#==========================================================================================================================
	#-----------------------------------------------------------Private methods
	#==========================================================================================================================
	def _extract_coefficient(self,x: str) -> int | float:
		#The default for an empty string is 1
		y = 1.0
		
		#If not empty
		if x!='':
			#If a fraction
			if '/' in x:
				x = x.split('/')
				#Reduce
				y = float(x[0])
				for i in x[1:]:
					y /= float(i)
			
			#If not a fraction		
			else:
				y = float(x)
				
		return y
	
	def _update_reaction(self, reaction: str) -> None:
		if '<=>' in reaction or '<->' in reaction:
			raise ValueError("Reversible reactions are not supported. Create a forward and reverse instance.")
		
		if '->' not in reaction:
			raise ValueError("Malformed reaction. Reactions must be in the form 'A + B -> C'.")
			
		#Format the empty spaces and assign
		reaction = re.sub(r'(\d)\s+([a-zA-Z])', r'\1\2', reaction)      #remove white spaces between coefficients and components
		self._reaction = re.sub(r'\s*(->|\+)\s*', r' \1 ', reaction)    #add white space around '+' and '->'
		
		#Split the reaction
		lhs, rhs = reaction.split('->')
		lhs, rhs = re.findall(_pattern_reaction, lhs), re.findall(_pattern_reaction, rhs)
		#Convert the coefficients
		lhs, rhs = [(-self._extract_coefficient(i),j) for i,j in lhs], [(self._extract_coefficient(i),j) for i,j in rhs]
		
		#Extract only the components
		components_lhs = [j for i,j in lhs]
		components_rhs = [j for i,j in rhs]
		
		#Check if a component is repeated
		if (
			len(components_lhs) != len(components_lhs_set := set(components_lhs)) 
			or 
			len(components_rhs) != len(components_rhs_set := set(components_rhs))
		):
			raise ValueError("Malformed reaction. Combine repeating components.")
		
		#Use the sets to get only unique entries and then sort
		self._components = sorted(list(components_lhs_set | components_rhs_set))    
		
		self._n_components = len(self._components)
		
		#Sum the coefficient for each component (in case this is an autocatalytic reaction)
		self._stoichiometric_coefficients = [float(np.sum([i for i,j in lhs+rhs if j==component])) for component in self._components]
		#Do not leave the coefficients as numpy types, because the type checks might blow up
		
		#If a rate law is not specified -> elementary reaction
		if not self._rate_law:
			#Flip the negative stoichiometric coefficients and drop the positive ones
			self._rate_law_powers = [float(np.sum([-i if j==component else 0 for i,j in lhs])) for component in self._components]
			
			#Combine into a string
			self._update_rate_law_equation()
	
	def _update_rate_law(self, rate_law: str) -> None:
		rate_law = re.sub(r'\s+', '', rate_law)                                    #remove any number of empty spaces
		rate_law = re.sub(r'\*\*', '^', rate_law)                                  #unify the power sign
		self._rate_law = rate_law if rate_law.startswith('k*') else 'k*'+rate_law
	
		#Split the rate law
		matches = re.findall(_pattern_rate_law, rate_law)
		matches = [(i,j.split('/')) if j else (i,[1]) for i,j in matches]
		matches = [(i,float(j[0])/float(j[1]) if len(j)>1 else float(j[0])) for i,j in matches]
		
		#Check for repeating components
		components = [i for i,j in matches]
		
		if len(components) != len(set(components)):
			raise ValueError("Malformed rate law. Combine repeating components.")
		
		#Initialize a list
		self._rate_law_powers = [0]*self._n_components
		
		#For each component power pair
		for component, power in matches:
			#If in components -> save power to the list
			if component in self._components:
				self._rate_law_powers[self._components.index(component)] = power
		
	def _format_rate_constant(self, parameters: int | float | tuple[int | float,...]) -> tuple:
		error_text = "The rate constant must be provided as a single number or as (preexponential factor, activation energy) or (reference rate constant, activation energy, reference temperature)."
		
		#If the rate constant is passed as a number
		if isinstance(parameters, (int,float)):
			return (parameters,0,0)
			
		#If it is iteratable
		elif isinstance(parameters, (tuple,list)):
		
			#If less than four parameters -> pad with zeroes
			if 1<=len(parameters)<=3:
				return (*parameters,*[0]*(3-len(parameters)))
				
			#Wrong input
			else:
				raise ValueError(error_text)
				
		#Wrong input
		else: 
			raise TypeError(error_text)
		
	def _get_stoichiometric_coefficient(self, component: str) -> int | float:
		return self._stoichiometric_coefficients[self._components.index(component)] if component in self._components else 0
		
	def _get_rate_law_power(self, component: str) -> int | float:
		return self._rate_law_powers[self._components.index(component)] if component in self._components else 0
		
	def _get_stoichiometric_coefficients(self, components: list[str] = None) -> list:
		return [
			#If the passed component is in the reaction -> return the coefficient
			self._stoichiometric_coefficients[self._components.index(component)]          
				
			if component in self._components else 
				                                         
			#Else -> return 0
			0 
				
			#Foe every component in the supplied list (if not supplied in self._components)
			for component in (self._components if components is None else components)
		]
		
	def _get_rate_law_powers(self, components: list[str] = None) -> list:
		return [
			#If the passed component is in the reaction -> return the coefficient
			self._rate_law_powers[self._components.index(component)] 
				
			if component in self._components else 
				
			#Else -> return 0
			0 
				
			#Foe every component in the supplied list (if not supplied in self._components)
			for component in (self._components if components is None else components)
		]
			
	def _to_tuple(self, x: list | None) -> tuple | None:
		return tuple(x) if x else x
		
	def _update_rate_law_equation(self) -> None:
		self._rate_law = '*'.join(
			['k']+[f"[{component}]^{power:g}" for component,power in zip(self._components,self._rate_law_powers) if power > 0]
		)

	#==========================================================================================================================
	#-----------------------------------------------------------Public methods
	#==========================================================================================================================
	#-----------------------------------------------------------Getter functions
	#List should be return as tuples so the user can't change them accidentally
	def get_stoichiometric_coefficient(self, component: str) -> int | float:
	
		#If the coefficients are initialized
		if self._components:
		
			if isinstance(component, (str)):
				return self._get_stoichiometric_coefficient(component)
				
			elif isinstance(component, (list,tuple)):
				return self._get_stoichiometric_coefficients(component)
				
			else:
				raise TypeError("Components need to be a string or list of strings.")
			
		#Else -> return None
		else:
			return None
		
	def get_rate_law_power(self, component: str) -> int | float:
	
		#If the powers are initialized
		if self._rate_law_powers:
		
			if isinstance(component, (str)):
				return self._get_rate_law_power(component)
				
			elif isinstance(component, (list,tuple)):
				return self._get_rate_law_powers(component)
				
			else:
				raise TypeError("Components need to be a string or list of strings.")
		
		#Else -> return None
		else:
			return None
		
	#-----------------------------------------------------------Setter functions
	def set_stoichiometric_coefficient(self, component: str, coefficient: int | float) -> None:
		if component in self._components:
			self._stoichiometric_coefficients[self._components.index(component)] = coefficient
		
	def set_rate_law_power(self, component: str, power: int | float) -> None:
		if not isinstance(power, (int, float)):
			raise TypeError("Rate law powers must be an instance of int or float.")
	
		if component in self._components:
			self._rate_law_powers[self._components.index(component)] = power
			self._update_rate_law_equation()
			
	def set_rate_constant_parameters(self, parameters: int | float | tuple[int | float,...]) -> None:
		self._rate_constant_parameters = self._format_rate_constant(parameters)
		self._temperature_dependent = sum(i != 0 for i in self._rate_constant_parameters) > 1
		
	def set_rate_law(self, rate_law: str) -> None:
		self._update_rate_law(rate_law)
		
	#-----------------------------------------------------------Calculations
	def rate_constant(self, T: float) -> float:
		k0, Ea, Tref = self._rate_constant_parameters
		return k0*np.exp(-Ea/_R*((1/T-1/Tref) if Tref else 1/T))
		
	
