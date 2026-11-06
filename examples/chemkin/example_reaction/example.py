#The reaction class is not exposed -> the reaction file needs to be imported
from ccstoolkit import chemkin

#The chemkin.Reaction class accepts up to three parameters:
#A string with a chemical reaction
reaction = '3/4A + 2B -> 0.5C + D'
#A string with a power law
law = 'k*[A]^3/2*[D]^0.5*[B]*[C]^0.25'
#A kinetic constant in the form of a number or tuple of up to three numbers (preexponential factor, activation energy, reference temperature)
k = (0.5,50e3)

#To create an instance you have to pass a reaction
r = chemkin.Reaction(reaction)
#The other two parameters are optional and need to be passed with keywords
r = chemkin.Reaction(reaction, rate_law=law)
r = chemkin.Reaction(reaction, rate_constant=k)
r = chemkin.Reaction(reaction, rate_law=law, rate_constant=k)

#The rate law and rate constant can be set at a later point
r.rate_law = '[D]^0.5*[B]'
r.rate_constant_parameters = (0.78,-5e3,350)

#You can also set the stoichiometric coefficient and rate law power for individual components
r.set_stoichiometric_coefficient('A',0)
r.set_rate_law_power('B',-1)

#You can get what you set 
print(r)
print(f"{r.reaction = }")
print(f"{r.rate_law = }")
print(f"{r.rate_constant_parameters = }")
#+ lists of components, stoichiometric coefficients, rate law powers and the rate constant equation
print(f"{r.components = }")
print(f"{r.stoichiometric_coefficients = }")
print(f"{r.rate_law_powers = }")
print(f"{r.rate_constant_equation = }")

#You can also get the stoichiometric coefficient and rate law power for individual components
print(f"{r.get_stoichiometric_coefficient('D') = }")
print(f"{r.get_rate_law_power('B') = }")
#You can also get the stoichiometric coefficients or rate law powers for a list of components
print(f"{r.get_stoichiometric_coefficient(['A','B','E','F','Methanol']) = }")
print(f"{r.get_rate_law_power(['A','B','E','F','Methanol']) = }")

#If the kinetic constant parameters are set, you can calculate the rate constant at a given temperature
print(f"{r.rate_constant(300) = }")

#When the rate law is not specified, it is treated as an elementary reaction and assigned automatically
reaction = '1/2A + B -> 2B'
r = chemkin.Reaction(reaction)
print(f"{r.reaction = }")
print(f"{r.rate_law = }")
print(f"{r.components = }")
print(f"{r.stoichiometric_coefficients = }")
print(f"{r.rate_law_powers = }")








