import numpy as np
from pathlib import Path
import matplotlib.pyplot as plt
from scipy.integrate import odeint

from ccstoolkit import chemkin

#chemkin.Scheme is a child class of chemkin.SchemCore
#It mostly has the same functionality, but makes the input easier by using the chemkin.Reaction class

#Consider the system of reactions
# N2O5 <=> NO2 + NO3 
# NO2 + NO3 -> NO + NO2 + O2
# NO + N2O5 -> 3 NO2
#Note that the first reaction is reversible. We need to split it into a forwards and backwards reactions.
# N2O5 -> NO2 + NO3 
# NO2 + NO3 -> N2O5
# NO2 + NO3 -> NO + NO2 + O2
# NO + N2O5 -> 3 NO2
#To create a scheme we need a list of Reaction instances
reactions = [
	chemkin.Reaction('N2O5 -> NO2 + NO3'),
	chemkin.Reaction('NO2 + NO3 -> N2O5'),
	chemkin.Reaction('NO2 + NO3 -> NO + NO2 + O2'),
	chemkin.Reaction('NO + N2O5 -> 3 NO2')
]
scheme = chemkin.Scheme(reactions)
#The scheme we created can be printed neatly with print
print(scheme)
#By default all reactions are assumed elementary, i.e. the rate law powers come from the lhs of the equations.
#If we want to specify a custom/effective rate law or kinetic constant parameters we do that in the reactions
scheme = chemkin.Scheme([
	chemkin.Reaction('N2O5 -> NO2 + NO3',rate_law='[N2O5]^0.5',rate_constant=1),
	chemkin.Reaction('NO2 + NO3 -> N2O5',rate_law='k*[NO2]*[NO3]^0.98',rate_constant=(1)),
	chemkin.Reaction('NO2 + NO3 -> NO + NO2 + O2',rate_constant=(1,2)),
	chemkin.Reaction('NO + N2O5 -> 3 NO2',rate_constant=(1,2,3))
])
print('\n',scheme)
#Note that each reaction gets a custom ID.
#If you want to control the IDs, you can create the scheme with a dictionary
reactions = {
	're1_fwd': chemkin.Reaction('N2O5 -> NO2 + NO3'),
	're1_bck': chemkin.Reaction('NO2 + NO3 -> N2O5'),
	're2': chemkin.Reaction('NO2 + NO3 -> NO + NO2 + O2'),
	're3': chemkin.Reaction('NO + N2O5 -> 3 NO2')
}
scheme = chemkin.Scheme(reactions)
print('\n',scheme)

#Once we have the scheme, we can:
#1. Access any off these properties
print('\n')
print(f'{scheme.n_components = }')
print(f'{scheme.n_reactions = }')
print(f'{scheme.components = }')
print(f'{scheme.reaction_IDs = }')
print(f'{scheme.stoichiometric_coefficients = }')
print(f'{scheme.rate_law_powers = }')
print(f'{scheme.rate_constants_parameters = }')

#2. Change
#a stoichiometric coefficient of a component for the whole matrix or for a single reaction
scheme.set_stoichiometric_coefficient('O2',0)			#coefficient = 0 in all reactions, i.e. constant
scheme.set_stoichiometric_coefficient('O2',1,'re2')		#coefficient = 1 in reaction re2 (counting starts from 0)
scheme.set_stoichiometric_coefficient('O2',1,2)			#coefficient = 1 in reaction re2 (counting starts from 0)
#the rate law power of a component in a reaction
scheme.set_rate_law_power('NO2',2,'re1_bck')			#re1_fwd ~ [NO2]^2
scheme.set_rate_law_power('NO2',1,0)					#re1_fwd ~ [NO2]^1
#the rate law of a reaction
scheme.set_rate_law('[NO2]^2','re2')					#re2 = k*[NO2]^2
scheme.set_rate_law('[NO2]^2*[NO3]^0.5',2)				#re2 = k*[NO2]^2*[NO3]^0.5
#all the rate constants
scheme.set_rate_constant([2,3,5,2])
#the rate constant of an individual reaction
scheme.set_rate_constant((4,500),'re1_bck')				#re1_fwd ~ 4*np.exp(-500/R/T)
scheme.set_rate_constant((4,500),0)						#re1_fwd ~ 4*np.exp(-500/R/T)
#the id of a reaction
scheme.change_id('re1_bck','z8')
#add a reaction (in so many alternative ways)
scheme.add_reaction(chemkin.Reaction('Na + H2O -> NaOH + 1/2H2'))
scheme = scheme + chemkin.Reaction('Na + H2O -> NaOH + 1/2H2')
scheme += chemkin.Reaction('Na + H2O -> NaOH + 1/2H2')
scheme = scheme | chemkin.Reaction('Na + H2O -> NaOH + 1/2H2')
scheme |= chemkin.Reaction('Na + H2O -> NaOH + 1/2H2')

scheme.add_reaction([chemkin.Reaction('Na + H2O -> NaOH + 1/2H2')])
scheme = scheme + [chemkin.Reaction('Na + H2O -> NaOH + 1/2H2')]
scheme += [chemkin.Reaction('Na + H2O -> NaOH + 1/2H2')]
scheme = scheme | [chemkin.Reaction('Na + H2O -> NaOH + 1/2H2')]
scheme |= [chemkin.Reaction('Na + H2O -> NaOH + 1/2H2')]

scheme.add_reaction({'g12': chemkin.Reaction('Na + H2O -> NaOH + 1/2H2')})
scheme = scheme + {'g12': chemkin.Reaction('Na + H2O -> NaOH + 1/2H2')}
scheme += {'g12': chemkin.Reaction('Na + H2O -> NaOH + 1/2H2')}
scheme = scheme | {'g12': chemkin.Reaction('Na + H2O -> NaOH + 1/2H2')}
scheme |= {'g12': chemkin.Reaction('Na + H2O -> NaOH + 1/2H2')}

#add multiple reactions
scheme.add_reaction([chemkin.Reaction('Na + H2O -> NaOH + 1/2H2'),chemkin.Reaction('K + H2O -> KOH + 1/2H2')])
scheme = scheme + [chemkin.Reaction('Na + H2O -> NaOH + 1/2H2'),chemkin.Reaction('K + H2O -> KOH + 1/2H2')]
scheme += [chemkin.Reaction('Na + H2O -> NaOH + 1/2H2'),chemkin.Reaction('K + H2O -> KOH + 1/2H2')]
scheme = scheme | [chemkin.Reaction('Na + H2O -> NaOH + 1/2H2'),chemkin.Reaction('K + H2O -> KOH + 1/2H2')]
scheme |= [chemkin.Reaction('Na + H2O -> NaOH + 1/2H2'),chemkin.Reaction('K + H2O -> KOH + 1/2H2')]

scheme.add_reaction({'g12': chemkin.Reaction('Na + H2O -> NaOH + 1/2H2'), 'g13': chemkin.Reaction('K + H2O -> KOH + 1/2H2')})
scheme = scheme + {'g12': chemkin.Reaction('Na + H2O -> NaOH + 1/2H2'), 'g13': chemkin.Reaction('K + H2O -> KOH + 1/2H2')}
scheme += {'g12': chemkin.Reaction('Na + H2O -> NaOH + 1/2H2'), 'g13': chemkin.Reaction('K + H2O -> KOH + 1/2H2')}
scheme = scheme | {'g12': chemkin.Reaction('Na + H2O -> NaOH + 1/2H2'), 'g13': chemkin.Reaction('K + H2O -> KOH + 1/2H2')}
scheme |= {'g12': chemkin.Reaction('Na + H2O -> NaOH + 1/2H2'), 'g13': chemkin.Reaction('K + H2O -> KOH + 1/2H2')}

#remove a reaction 
scheme.remove_reaction('g12')
scheme = scheme - 'g12'
scheme -= 'g12'

scheme.remove_reaction(['g12'])
scheme = scheme - ['g12']
scheme -= ['g12']

scheme.remove_reaction(chemkin.Reaction('Na + H2O -> NaOH + 1/2H2'))
scheme = scheme - chemkin.Reaction('Na + H2O -> NaOH + 1/2H2')
scheme -= chemkin.Reaction('Na + H2O -> NaOH + 1/2H2')

scheme.remove_reaction([chemkin.Reaction('Na + H2O -> NaOH + 1/2H2')])
scheme = scheme - [chemkin.Reaction('Na + H2O -> NaOH + 1/2H2')]
scheme -= [chemkin.Reaction('Na + H2O -> NaOH + 1/2H2')]

#remove multiple reactions
scheme.remove_reaction(['g12',chemkin.Reaction('K + H2O -> KOH + 1/2H2')])
scheme = scheme - ['g12',chemkin.Reaction('K + H2O -> KOH + 1/2H2')]
scheme -= ['g12',chemkin.Reaction('K + H2O -> KOH + 1/2H2')]

print('\n',scheme)

#3. Calculate 
#the rate constants at a given temperature 
print('\n')
print(f'{scheme.rate_constants(300) = }')				#300 K
#the reaction rates at given concentrations and rate constants
c = [1]*scheme.n_components
k = [1]*scheme.n_reactions
print(f'{scheme.rates(c,k) = }')
#Note that the rate constants are not passed automatically to the rate calculation. 
#That is why you do not have to specify them.
#The only functionality that specifying the rate constant parameters adds is the option to calculate them at a given temperature.


#Let's test it on experimental data
#Let's load up preformatted experimental data from 
#Blackwood, Thomas Robert. A Study of the Reaction Between Hydrogen-sulfide and Nitrogen-dioxide in the Presence of Air. University of Michigan, 1970.
Blackwood_data_path = Path(__file__).parent.parent / "Blackwood_data.npy"
Blackwood_data = np.load(Blackwood_data_path, allow_pickle=True)

#In his dissertation, Blackwood considers one net reaction 
# H2S + 3NO2 -> SO2 + 3NO + H2O
#with an empirical rate law
# r = k*[H2S]**0.725*[NO2]**1.83
#and rate constant
# k = 8.57e-5*np.exp(15.5e3/R/T)

#Lets turn this into a chemkin.Reaction
reactions = [
	chemkin.Reaction('H2S + 3NO2 -> SO2 + 3NO + H2O', rate_law='k*[H2S]^0.725*[NO2]^1.83', rate_constant=(8.57e-5,-15.5e3))
]
#Now we can create the model
model_1 = chemkin.Scheme(reactions)
#In Blackwoods experiments, the concentration of NO2 is assumed constant, since it gets replenished by the reaction 2NO + O2 -> 2NO2 (where O2 is in huge excess)
#To achieve this we can set the stoichiometric coefficient of NO2 to 0. Then it will never get depleted.
model_1.set_stoichiometric_coefficient('NO2',0)
#This could have also be done for the original instance of the Reaction before creating the Scheme

#Let's also test out a second model that has three reactions
# H2S + NO2 -> S + NO + H2O					r = k*[H2S]*[NO2]					k = 2.79e-05
# H2S + 3NO2 -> SO2 + 3NO + H2O				r = k*[H2S]**0.5*[NO2]**(3/2)		k = 4.17*np.exp(-50e3/R*(1/T-1/298.15))
# 2NO + O2 -> 2NO2							r = k*[NO]**2*[O2]					k = 0.0012*np.exp(4406.42/R/T)
#Lets turn this into a chemkin.Reaction
reactions = [
	chemkin.Reaction('H2S + NO2 -> S + NO + H2O', rate_constant=2.79e-05),
	chemkin.Reaction('H2S + 3NO2 -> SO2 + 3NO + H2O', rate_law='k*[H2S]^0.5*[NO2]**(3/2)', rate_constant=(0.0275,50e3,298.15)),
	chemkin.Reaction('2NO + O2 -> 2NO2', rate_constant=(0.0012,-4406.42))
]
#Note that for two of the three reactions the rate law is as if they were elementary reactions.
#Therefore, we did not need to specify it.
#Now we can create the model
model_2 = chemkin.Scheme(reactions)
#Since O2 is in huge excess, it is constant
model_2.set_stoichiometric_coefficient('O2',0)

print('\n',model_1)
print('\n',model_2)

#To use our models we need a way of integrating the differential equations
#Let's make a function simulating a batch reactor
def batch(c_0: list, t_max: float, scheme: chemkin.SchemeCore) -> tuple[list[float], list[list]]:
#The function takes in the initial concentrations, the duration of the experiment and an instance of chemkin.SchemeCore
#It returns the time as an array and the concentrations as a matrix

	#Let's assign the stoichiometric coefficients to a local variable
	nu = scheme.stoichiometric_coefficients
	#Calculate the rate constants at the temperature we are interested in
	k = scheme.rate_constants(298.15)
	
	#Create a function that returns the rates of the reactions at a given yield
	def sode(xi: list, t: float) -> list:
		#Calculate the current concentrations
		c = c_0+xi@nu
		#Just in case it overshot, let's make the negative concentrations 0
		c = np.where(c > 0, c, 0)

		#Return the reaction rates at these concentrations
		return scheme.rates(c,k)
	
	#Initially the yields are 0	
	xi_0 = [0]*scheme.n_reactions	
	#The vector along which we will integrate									
	t = np.linspace(0, t_max, 1000)	
	#Integrate								   
	sol = odeint(sode, xi_0, t, rtol=1e-4)
	
	#Return time and concentrations
	return t, c_0+sol@nu

#Now we can plot the data and compare with our models

#The molar concentration of oxygen in air is
O2 = 8.583552262

#Create a figure
plt.figure(figsize=(14, 15))

#For each dataset (initial H2S)
for cnt,set_ in enumerate(Blackwood_data):
	
	#For each subset (initial NO2)
	for NO20,X,Y in zip(set_['NO20'],set_['t'],set_['H2S']):
		#Plot the experimental data twice, once for each model
		for cnt2 in range(2):
			#Switch to subplot
			plt.subplot(2,2,1+cnt+2*cnt2)
			
			#Plot experimental data
			pnt = plt.plot(X,Y,'o--',label=f"{NO20['ppm']} ppm NO$_2$")
			
			#Add a label
			plt.ylabel(r'H$_2$S [mM]', fontsize=20)
		
		#Plot the first model
		plt.subplot(2,2,1+cnt)
		#The initial concentrations are
		c0 = [0,set_['H2S0']['mM'],0,NO20['mM'],0]  #['H2O', 'H2S', 'NO', 'NO2', 'SO2']
		#Simulate the reactor
		t, c = batch(c0,max(X)*60,model_1)
		#The concentrations can be unpacked as
		H2O, H2S, NO, NO2, SO2 = c.T
		plt.plot(t/60,H2S,lw=2,color=pnt[0].get_color())
		
		#Plot the second model
		plt.subplot(2,2,3+cnt)
		#Simulate the reactor
		t, c = batch([0,set_['H2S0']['mM'],0,NO20['mM'],O2,0,0],max(X)*60,model_2)
		#Use c.T[1] directly (1 is the index of H2S in components)
		plt.plot(t/60,c.T[1],lw=2,color=pnt[0].get_color())
	
	#Add labels and titles
	plt.subplot(2,2,1+cnt)
	plt.legend(frameon=False,fontsize=16)
	plt.title(f"{set_['H2S0']['ppm']} ppm H$_2$S", fontsize=20)
	
	plt.subplot(2,2,3+cnt)
	plt.xlabel(r'$t$ [min]', fontsize=20)

#Show
plt.show()







