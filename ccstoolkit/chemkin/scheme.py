#==============================================================================================================================
#-----------------------------------------------------------Imports
#==============================================================================================================================
import re
import copy
import numpy as np
from tabulate import tabulate

from .reaction import Reaction
from .scheme_core import SchemeCore

#==============================================================================================================================
#-----------------------------------------------------------Main class
#==============================================================================================================================
class Scheme(SchemeCore):
	#==========================================================================================================================
	#-----------------------------------------------------------Constructor
	#==========================================================================================================================
	def __init__(self, reactions: dict[str, Reaction] | list[Reaction]) -> None:
	
		#-----------------------------------------------------------Declare the attributes
		self._reactions: dict[str, Reaction] = dict()
		self._temperature_dependent: bool = True
		self._reaction_IDs: tuple[str,...] = tuple()
		
		#-----------------------------------------------------------Check and assign the input
		self._check_input_type(reactions)
		
		#If list
		if isinstance(reactions, list):
			#Give ids to the reactions
			self._reactions = {f'r{i}': reaction for i,reaction in enumerate(reactions, start=1)}
			
		#If dict
		elif isinstance(reactions, dict):
			#Copy
			self._reactions = reactions.copy()
			
		#Sort and initialise the parent class
		self.update()
		
	#==========================================================================================================================
	#-----------------------------------------------------------Properties
	#==========================================================================================================================
	@property
	def reaction_IDs(self) -> tuple[str,...]:
		return self._reaction_IDs
		
	#==========================================================================================================================
	#-----------------------------------------------------------Dunder methods
	#==========================================================================================================================
	#Add a print option
	def __str__(self) -> str:
		return tabulate(
			[(id_, reaction.reaction, reaction.rate_law, reaction.rate_constant_equation) for id_, reaction in self._reactions.items()], 
			['ID', 'Reaction', 'Rate law', 'Rate constant']
		)
		
	def __add__(self, reactions: Reaction | dict[str, Reaction] | list[Reaction]) -> 'Scheme':
		new = self.copy()
		
		new._add_reaction(reactions)
		
		return new
	
	def __or__(self, reaction: Reaction | dict[str, Reaction]) -> 'Scheme': 
		return self.__add__(reaction)
		
	def __sub__(self, target: str | Reaction | list[str | Reaction]) -> 'Scheme':
		new = self.copy()
		
		new._remove_reaction(target)
		
		return new
	
	#==========================================================================================================================
	#-----------------------------------------------------------Private methods
	#==========================================================================================================================
	def _check_input_type(self, reactions) -> None:
		if isinstance(reactions, (list,dict)):
			if isinstance(reactions, dict):
				reactions = reactions.values()
				
			for reaction in reactions:
				if not isinstance(reaction, Reaction):
					raise TypeError('All reactions must be an instance of Reaction.')
				
		else:
			raise TypeError("Reactions must be supplied as a list or dict.")
	
	def _add_single_reaction(self, reaction: Reaction, id_: str = '') -> None:
		if not isinstance(reaction, Reaction):
			raise TypeError("New reactions must be an instance of Reaction.")
			
		#If reaction already in scheme -> skip
		if reaction.reaction in [reaction_.reaction for reaction_ in self._reactions.values()]:
			return None
			
		#If no ID provided -> find the first missing 'r'
		if id_=='':
			id_ = 1
			while f'r{id_}' in self._reactions:
				id_ += 1
			
			id_ = f'r{id_}'
		
		self._reactions[id_] = reaction
		
	def _add_multiple_reactions(self, reactions: dict[str, Reaction] | list[Reaction]) -> None:
		#Check input
		self._check_input_type(reactions)
			
		#If a dict is passed
		if isinstance(reactions, dict):
			#For each entry
			for key, item in reactions.items():
				#Check for duplicate keys
				if key in self._reactions:
					raise ValueError(f'{key} is already used.')
				
				#Add reaction
				self._add_single_reaction(item,key)
			
		#If a list is passed		
		else:
			#For each entry
			for item in reactions:
				#Add reaction
				self._add_single_reaction(item)
			
	def _add_reaction(self, new: Reaction | dict[str, Reaction] | list[Reaction]) -> None:
		if isinstance(new, Reaction):
			self._add_single_reaction(new)
			
		elif isinstance(new, (dict,list)):
			self._add_multiple_reactions(new)
		
		else:
			raise TypeError("New reactions must be an instance of Reaction or a list/dict of Reaction.")
			
		self.update() 
		
	def _remove_single_reaction(self, target: str | Reaction) -> None:
		if len(self._reactions)<2:
			raise ValueError("Cannot remove all reactions from the scheme.")
	
		if isinstance(target, str):
			self._reactions = {id_: reaction for id_, reaction in self._reactions.items() if id_ != target}
			
		elif isinstance(target, Reaction):
			self._reactions = {id_: reaction for id_, reaction in self._reactions.items() if reaction.reaction != target.reaction}
			
		else:
			raise TypeError("To remove reactions provide a reaction ID, an instance of Reaction or a list of those. Use print() on the Scheme object to see the available reaction IDs.")
	
	def _remove_reaction(self, target: str | Reaction | list[str | Reaction]) -> None:
		if isinstance(target, list):
			for target_ in target:
				self._remove_single_reaction(target_)
			
		else:
			self._remove_single_reaction(target)
			
		self.update()
		
	def _get_reaction(self, id_: str | int) -> Reaction:
		if isinstance(id_, str):
			return self._reactions[id_]
			
		elif isinstance(id_, int):
			return list(self._reactions.values())[id_]
		
		else:
			raise TypeError("Reactions can be referenced by ID or by index. Use print() on the Scheme object to see the available reaction IDs.")
			
	def _apply_to_reaction(self, fn, *args, id_: str | int | None) -> None:
		if id_ is not None:
			fn(self._get_reaction(id_),*args)
		else:
			reactions = list(self._reactions.values())

			for i, reaction in enumerate(reactions):
				fn(reaction, *[
					arg[i] if isinstance(arg, list) else arg
					for arg in args
				])
			
		self.update()
			
	#==========================================================================================================================
	#-----------------------------------------------------------Public methods
	#==========================================================================================================================
	def update(self) -> None:
		#Remove duplicate reactions
		seen = set()
		self._reactions = {
			id_: reaction
			for id_, reaction in self._reactions.items()
			if reaction.reaction not in seen and not seen.add(reaction.reaction)
		}
		#Only the first occurrence is saved
	
		#Sort by reaction id
		self._reactions = dict(sorted(self._reactions.items()))
			
		#Extract what is needed from the reactions
		components = sorted(list({component for reaction in self._reactions.values() for component in reaction.components}))
		stoichiometric_coefficients = [reaction.get_stoichiometric_coefficient(components) for reaction in self._reactions.values()]
		rate_law_powers = [reaction.get_rate_law_power(components) for reaction in self._reactions.values()]
		rate_constants = [reaction.rate_constant_parameters for reaction in self._reactions.values()]
		
		self._temperature_dependent = any([reaction._temperature_dependent for reaction in self._reactions.values()])
		self._reaction_IDs = [id_ for id_ in self._reactions.keys()]
		
		#Run the SchemeCore constructor
		super().__init__(components, stoichiometric_coefficients, rate_law_powers, rate_constants)
		
	def copy(self) -> 'Scheme':
		return copy.deepcopy(self)
		
	def add_reaction(self, new) -> None:
		self._add_reaction(new)
		
	def remove_reaction(self, target) -> None:
		self._remove_reaction(target)
		
	def change_id(self, old: str, new: str) -> None:
		if new in self._reactions:
			raise ValueError(f'Key {new} already in use.')
			
		self._reactions[new] = self._reactions.pop(old)
		self.update()
		
	#-----------------------------------------------------------Setter functions
	def set_rate_law(self, rate_law: str, id_: str | int) -> None:
		self._apply_to_reaction(Reaction.set_rate_law, rate_law, id_=id_)
		
	def set_stoichiometric_coefficient(self, component: str, coefficient: int | float, id_: str | int | None = None) -> None:
		self._apply_to_reaction(Reaction.set_stoichiometric_coefficient, component, coefficient, id_=id_)
		
	def set_rate_law_power(self, component: str, power: int | float, id_: str | int | None = None) -> None:
		self._apply_to_reaction(Reaction.set_rate_law_power, component, power, id_=id_)
		
	def set_rate_constant(self,
		k: int | float | tuple[int | float,...] | list[int | float | tuple[int | float,...]], 
		id_: str | int | None = None
	) -> None:
		self._apply_to_reaction(Reaction.set_rate_constant_parameters, k, id_=id_)
	
	

'''def plot_scheme(self, filename=None, show=True):
		
		def _parse_species_side(side):
			result = []
			for item in side.split("+"):
				item = item.strip()
				item = re.sub(r"^\d+", "", item)
				result.append(item.strip())
			return result

		def new_repeat_node(species):
			if species not in repeat_counter:
				repeat_counter[species] = 1
			else:
				repeat_counter[species] += 1
			return (species + "_regen_" + str(repeat_counter[species]))

		def follow_species(species):
			if species in visited_species:
				new_id = new_repeat_node(species)
				nodes[new_id] = "[" + species + "]"
				return new_id

			visited_species.add(species)
			nodes[species] = species
			consuming = []

			for reaction in reactions:
				if species in reaction["reactants"]:
					consuming.append(reaction)

			if not consuming:
				return species

			for reaction in consuming:
				buffers = []

				for reactant in reaction["reactants"]:
					if reactant != species and species_type.get(reactant) == "buffered":
						buffers.append(reactant)

				label = ",".join(buffers)

				for product in reaction["products"]:
					if product == species:
						continue
					if species_type.get(product) == "buffered":
						continue
					if species_type.get(product) == "stable" or product not in reacting_species:
						nodes[product] = product
						edges.append((species, product, label))
					else:
						child = follow_species(product)
						edges.append((species, child, label))

			return species

		species_type = {}
		reactions = []
		all_products = set()
		reacting_species = set()
		starts = set()
		
		for s in self.scheme._species:
			species_type[s["name"]] = s["type"]

		for reaction in self.scheme._reactions:
			lhs, rhs = reaction["equation"].split("->")
			reactants = _parse_species_side(lhs.strip())
			products = _parse_species_side(rhs.strip())
			reactions.append({"id": reaction["name"], "reactants": reactants, "products": products})

		for reaction in reactions:
			all_products.update(reaction["products"])
			reacting_species.update(reaction["reactants"])

		for reaction in reactions:
			for species in reaction["reactants"]:
				if species not in all_products and species_type.get(species) != "buffered":
					starts.add(species)
		# starts.add("bu2o2")
		if not starts:
			for reaction in reactions:
				for species in reaction["reactants"]:
					for s in self.scheme._species:
						if s["name"] == species and s["initial concentration"] > 0:
							starts.add(species)

		nodes = {}
		edges = []
		visited_species = set()
		repeat_counter = {}

		for start in starts:
			follow_species(start)

		dot = Digraph("reaction_mechanism", format="svg")
		dot.attr(rankdir="LR", splines="polyline", nodesep="0.6", ranksep="1.2")

		for node, label in nodes.items():
			dot.node(node, label, shape="plaintext")

		for start, end, label in edges:
			if label:
				dot.edge(start, end, label=label)
			else:
				dot.edge(start, end)

		# saves data 
		# if filename = none, shows scheme and saves no data
		svg_bytes = dot.pipe(format="svg")
		# if filename is not none, saves as file
		if filename is not None:
			with open(filename + ".svg", "wb") as f:
				f.write(svg_bytes)

		if show:
			png_bytes = cairosvg.svg2png(bytestring=svg_bytes, dpi=300)
			plt.figure(figsize=(9,5))
			plt.imshow(mpimg.imread(io.BytesIO(png_bytes), format="png"))
			plt.axis("off")
			plt.title("Reaction Mechanism", fontsize=14)
			plt.show()'''
