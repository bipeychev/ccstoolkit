#==============================================================================================================================
#-----------------------------------------------------------Imports
#==============================================================================================================================
import os
import re
from dataclasses import dataclass

from . import Reaction, Scheme, Reactor

#==============================================================================================================================
#-----------------------------------------------------------Global variables
#==============================================================================================================================
_pattern_tags = r'^\[([^\]\n]+)\]\s*\n(.*?)(?:\n)?(?=^\[[^\]\n]+\]\s*$|\Z)'
#By default:
#^ matches only the beginning of the entire string.
#$ matches only the end of the entire string.
#. matches any char but \n
#With MULTILINE:
#^ matches the beginning of each line.
#$ matches the end of each line.
#With DOTALL
#. matches any char

#^ beginning of a line                             
#\[ literal opening square bracket
#() capture group
#[^\]\n] matches any single character except closing square bracket and \n
#+ one or more occurrences
#\] literal closing square bracket
#\[([^\]\n]+)\] matches one or more chars closed between [] on the same line   
#^\[([^\]\n]+)\] => won't work if there are chars before the opening bracket

#\s matches a white space
#* zero or more occurrences
#\n matches a new line
#\s*\n skips white spaces (if any) and the new line (matches but doesn't capture) 
#^\[([^\]\n]+)\]\s*\n => won't work if there are non-white space chars after the closing bracket

#() capture group
#. everything
#*zero or more occurrences
#? lazy, i.e. matches as little as possible while still allowing the rest of the regex to succeed
#(.*?) capture everything lazily

#(?:) matching group that consumes (greedy; does not capture)
#(?:)? optional matching group that consumes (does not capture)
#\n new line char
#(?:\n)? optionally matches a new line => this way it does not go into the last group

#(?=) matching group that does not consume (not greedy; does not capture) (positive lookahead assertion)
#$ end of line
#^\[[^\]\n]+\]\s*$ matches one or more chars closed between [] on the same line
#| or
#\Z end of text
#^\[[^\]\n]+\]\s*$|\Z that or end of file
#(?=^\[[^\]\n]+\]\s*$|\Z) => closes the pattern when on the next [tag] or end of file

#==============================================================================================================================
#-----------------------------------------------------------Private
#==============================================================================================================================
_keyword_map = {
	"TYPE": ("reactor_type", str),
	"VOLUME": ("volume", float),
	"CS AREA": ("cs_area", float),
	"LENGTH": ("length", float),
	"NAME": ("name", str),
	"REACTION TIME": ("run_time", float),
	"GRID POINTS": ("N_grid", int),
	"TEMPERATURE": ("temperature", float),
}

#==============================================================================================================================
#-----------------------------------------------------------Classes
#==============================================================================================================================
@dataclass
class _ParseResult:
	scheme: Scheme
	reactor: Reactor
	#experiment: ... | None = None
	#fit: ... | None = None
	
#==============================================================================================================================
#-----------------------------------------------------------Functions
#==============================================================================================================================
def parse_input(input_data):
	#If path -> read file
	if os.path.isfile(input_data):
		with open(input_data, "r") as file:
			input_text = file.read()
			
	#Else
	else:
		input_text = input_data
		
	#Remove comments and empty lines
	input_text = re.sub(r'#.*', '', input_text)           #match everything after # before EOL
	input_text = '\n'.join(line for line_ in input_text.splitlines() if (line:=line_.strip()))
	
	#Combine tabs
	input_text = re.sub(r'\t+', ' ', input_text)           #match one or more tabs and replace them with a space
	
	#Split
	input_data = re.findall(_pattern_tags, input_text, re.DOTALL | re.MULTILINE)
	
	#Get the tags
	tags = [tag for tag, text in input_data]
	has_duplicates = len(tags) != len(set(tags))     #Should we raise an error? Only the last one will be preserved when converting to a dict.
	
	#Convert to a dict for easy lookup
	input_data = dict(input_data)
	
	#------------------------------------------------------------------Check for the tags we need                                
	#Which ones do we need though?
	mandatory_tags = {'REACTIONS', 'RUNS'}
	missing = mandatory_tags - input_data.keys()
	if missing:
		raise ValueError(f'Missing mandatory tags: {", ".join(sorted(missing))}')
	
	#------------------------------------------------------------------Scheme
	#Split reactions
	reactions = {i: Reaction(j) for i,j in [line.split(':') for line in input_data['REACTIONS'].splitlines()]}
	
	if 'RATE CONSTANTS' in input_data:
		for i,j in [line.split(':') for line in input_data['RATE CONSTANTS'].splitlines()]:
			params = tuple(float(k) for k in re.sub(r'\s+', '', j).split(',') if k)
			if i in reactions:
				reactions[i].set_rate_constant_parameters(params)
				
	if 'RATE LAWS' in input_data:
		for i,j in [line.split(':') for line in input_data['RATE LAWS'].splitlines()]:
			if i in reactions:
				reactions[i].set_rate_law(j)
	#TODO - combine these two
	
	scheme = Scheme(reactions)
				
	#------------------------------------------------------------------Reactor
	if 'REACTOR' in input_data:
	
		kwargs = dict()
		
		for line in input_data['REACTOR'].splitlines():
			key, value = line.split(' = ')
			attr = _keyword_map.get(key.upper())

			if attr is not None:
				attr, converter = attr
				kwargs[attr] = converter(value)
	
		reactor = Reactor(**kwargs)
		
	if 'RUNS' in input_data:
	
		if "reactor" not in locals():
			reactor = Reactor()
		
		for run in re.split(r"\s*\bnext\b\s*", input_data['RUNS'], flags=re.IGNORECASE):
			kwargs = dict()
			c0 = dict()
			kept_constant = list()
		
			for line in run.splitlines():
				key, value = line.split(' = ')
				attr = _keyword_map.get(key.upper())
				
				if attr is not None:
					attr, converter = attr
					kwargs[attr] = converter(value)
					
				else:
					if '*' in value:
						kept_constant += [key]
					c0[key] = float(value.replace('*',''))
					
			run_scheme = scheme.copy()
			
			for component in kept_constant:
				run_scheme.set_stoichiometric_coefficient(component,0)
				
			reactor.run(scheme=run_scheme,init_conc=c0,**kwargs)
	
	#------------------------------------------------------------------Fit
	#input_data is a dict
	
	#------------------------------------------------------------------Return
	return _ParseResult(scheme=scheme,reactor=reactor)


		
		

