import numpy as np
from pathlib import Path
import matplotlib.pyplot as plt
from scipy.integrate import odeint

from ccstoolkit import chemkin

#To create a scheme we need three things - a list of components, a matrix of stoichiometric coefficients, and a matrix of power law coefficients
#First let's consider a system of reactions:
# N2O5 <=> NO2 + NO3 
# NO2 + NO3 -> NO + NO2 + O2
# NO + N2O5 -> 3 NO2
#Note that the first reaction is reversible. We need to split it into a forwards and backwards reactions.
# r1: N2O5 -> NO2 + NO3 
# r2: NO2 + NO3 -> N2O5
# r3: NO2 + NO3 -> NO + NO2 + O2
# r4: NO + N2O5 -> 3 NO2
#We also gave them names (r1, r2,...) to we can keep track easier.
#The components/unique species are
components = ['N2O5', 'NO2', 'NO3', 'NO', 'O2']
#The stoichiometric coefficients are
stoichiometric_coefficients = [
	[-1,1,1,0,0],						#r1
	[1,-1,-1,0,0],						#r2
	[0,0,-1,1,1],						#r3
	[-1,3,0,-1,0],						#r4
]
#Each row is a reaction and each column is a component.
#If all reaction are elementary, then the coefficients in the rate power law are usually the absolute value of the negative stoichiometric coefficients
#This is a case with an exception. As you can see, in r3, NO2 is added on both sides. 
#That is to say that it goes into the rate law, but is not depleted.
rate_law_powers = [
	[1,0,0,0,0],						#r1 ~ [N2O5]
	[0,1,1,0,0],						#r2 ~ [NO2]*[NO3]
	[0,1,1,0,0],						#r3 ~ [NO2]*[NO3]
	[1,0,0,1,0],						#r4 ~ [N2O5]*[NO]
]
#Now we can create a SchemeCore instance:
scheme = chemkin.SchemeCore(components, stoichiometric_coefficients, rate_law_powers)
#Furthermore, we could also define the rate constants of each reaction
rate_constants = [
	1,									#k1 = 1
	(1),								#k2 = 1
	(1,2),								#k3 = 1*np.exp(-2/R/T)
	(1,2,3)								#k4 = 1*np.exp(-2/R*(1/T-1/3))
]
#The accepted format of rate constants is as a number or as a tuple of rate constant parameters (up to three):
#reference constant/preexponential factor, activation energy, reference temperature (in that order)
#We can add the rate constants to the scheme
scheme.set_rate_constant(rate_constants)
#or we could create the scheme with the rate constants
scheme = chemkin.SchemeCore(components, stoichiometric_coefficients, rate_law_powers, rate_constants)

#Once we have the scheme set up we can:
#1. Access any off these properties
print(f'{scheme.n_components = }')
print(f'{scheme.n_reactions = }')
print(f'{scheme.components = }')
print(f'{scheme.stoichiometric_coefficients = }')
print(f'{scheme.rate_law_powers = }')
print(f'{scheme.rate_constants_parameters = }')

#2. Change
#a stoichiometric coefficient of a component for the whole matrix or for a single reaction
scheme.set_stoichiometric_coefficient('O2',0)		#coefficient = 0 in all reactions, i.e. constant
scheme.set_stoichiometric_coefficient('O2',1,2)		#coefficient = 1 in reaction r3 (counting starts from 0)
#the rate law power of a component in a reaction
scheme.set_rate_law_power('NO2',1,0)				#r1 ~ [NO2]^1
#the rate constants
scheme.set_rate_constant([2,2,2,2])
#after the first initialization, the rate constant can also be set for each reaction individually
scheme.set_rate_constant((4,500,400),0)				#r1 ~ 4*np.exp(-500/R*(1/T-1/400))

#3. Calculate 
#the rate constants at a given temperature 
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

#To create a chemkin.SchemeCore instance for this scheme we need:
#1. A list of all the components
components = ['H2O', 'H2S', 'NO', 'NO2', 'SO2']
#2. A list of the stoichiometric coefficients of the component for each reaction 
stoichiometric_coefficients = [
	[1,-1,3,-3,1]						# H2S + 3NO2 -> SO2 + 3NO + H2O
] 
#3. A list of the rate law powers for each reaction
rate_law_powers =  [
	[0,0.725,0,1.83,0]					# r = k*[H2S]**0.725*[NO2]**1.83
] 
#In both cases, each entry is a list that corresponds to the substances in components
#4. A list of the rate constants parameters for each reaction
rate_constants = [
	(8.57e-5,-15.5e3)					# k = 8.57e-5*np.exp(15.5e3/R/T)
]

#Now we can create the model
model_1 = chemkin.SchemeCore(components, stoichiometric_coefficients, rate_law_powers, rate_constants)
#In Blackwoods experiments, the concentration of NO2 is assumed constant, since it gets replenished by the reaction 2NO + O2 -> 2NO2 (where O2 is in huge excess)
#To achieve this we can set the stoichiometric coefficient of NO2 to 0. Then it will never get depleted.
model_1.set_stoichiometric_coefficient('NO2',0)
#This could have also be done in the original declaration of stoichiometric_coefficients

#Let's also test out a second model that has three reactions
# H2S + NO2 -> S + NO + H2O
# H2S + 3NO2 -> SO2 + 3NO + H2O
# 2NO + O2 -> 2NO2
#Because of the other two reactions, we have two extra components
components = ['H2O', 'H2S', 'NO', 'NO2', 'O2', 'S', 'SO2'] 
#There is no issue also adding additional inert components as long as that is reflected in the stoichiometric and power law matrices
stoichiometric_coefficients = [
	[1,-1,1,-1,0,1,0],					# H2S + NO2 -> S + NO + H2O
	[1,-1,3,-3,0,0,1],					# H2S + 3NO2 -> SO2 + 3NO + H2O
	[0,0,-2,2,-1,0,0]					# 2NO + O2 -> 2NO2
] 
rate_law_powers =  [
	[0,1,0,1,0,0,0],					# r = k*[H2S]*[NO2]
	[0,0.5,0,3/2,0,0,0],				# r = k*[H2S]**0.5*[NO2]**(3/2)
	[0,0,2,0,1,0,0]						# r = k*[NO]**2*[O2]
] 
rate_constants = [
	2.79e-05,							# k = 2.79e-05		
	(0.0275,50e3,298.15),				# k = 0.0275*np.exp(-50e3/R*(1/T-1/298.15))	
	(0.0012, -4406.42)					# k = 0.0012*np.exp(4406.42/R/T)
]
model_2 = chemkin.SchemeCore(components, stoichiometric_coefficients, rate_law_powers)
#In this case we want schemeCore to calculate the rate constants at the reactor temperature, so let's set the rate constant parameters
model_2.set_rate_constant(rate_constants)
#Since O2 is in huge excess, it is constant
model_2.set_stoichiometric_coefficient('O2',0)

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

