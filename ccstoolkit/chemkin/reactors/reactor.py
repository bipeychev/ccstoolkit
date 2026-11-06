#==============================================================================================================================
#-----------------------------------------------------------Imports
#==============================================================================================================================
from .reactor_types import *

#==============================================================================================================================
#-----------------------------------------------------------Main class
#==============================================================================================================================
#Should the type be inferred?
class Reactor():
	#Types of reactors
	classes = {
		"batch": {'class': Batch, 'name': 'Batch', 'info': 'if only i had a description of each class'},
		"cstr": {'class': CSTR, 'name': 'CSTR', 'info': 'if only i had a description of each class'},
		"pfr": {'class': PFR, 'name': 'PFR', 'info': 'if only i had a description of each class'},
		"pfrpolyt": {'class': PFRpolyT, 'name': 'PFRpolyT', 'info': 'if only i had a description of each class'},
	}

	def __new__(cls, *args, reactor_type: str = 'batch', **kwargs):
		
		#Check if type exists
		if reactor_type.lower() not in cls.classes:
			raise ValueError(f"Unknown reactor type: {reactor_type}")

		#Return an instance of the correct reactor
		return cls.classes[reactor_type.lower()]['class'](*args, **kwargs)
		
	@classmethod
	def available_types(cls):
		return [i['name'] for i in cls.classes.values()]
