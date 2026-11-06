import numpy as np
from pathlib import Path
import matplotlib.pyplot as plt

from ccstoolkit.chemkin import Reaction, Scheme, Reactor

#The chemkin.Reactor class represents a physical reactor. It can be initialised as
reactor = Reactor(reactor_type="batch", volume=100, cs_area=20, length=5)
print(reactor)
#None of those parameters are required. 
#By default the reactor type is batch.
#To see all available types use
print('')
print(Reactor.available_types())
#The dimensions are by default None. They are only relevant in some cases and can be omitted altogether or set later.
reactor = Reactor()
reactor.length = 10
reactor.cs_area = 20
reactor.calc_volume()

#Consider the system of reactions
# N2O5 <=> NO2 + NO3 
# NO2 + NO3 -> NO + NO2 + O2
# NO + N2O5 -> 3 NO2
#Let's create a scheme with those reaction.
scheme = Scheme([
	Reaction('N2O5 -> NO2 + NO3',rate_law='[N2O5]^0.5',rate_constant=1),
	Reaction('NO2 + NO3 -> N2O5',rate_law='k*[NO2]*[NO3]^0.98',rate_constant=(1)),
	Reaction('NO2 + NO3 -> NO + NO2 + O2',rate_constant=(1,2)),
	Reaction('NO + N2O5 -> 3 NO2',rate_constant=(1,2,3))
])
#For more detail about Scheme and Reaction see the other examples

#We can use the reactor instance to simulate this reaction mechanism in a batch reactor.
#To do that we need:
#initial concentrations
c0 = {'N2O5': 0.5}
#how long we are running the reactor for
t = 600
#temperature (if the rate constant we have set are temperature dependent)
T = 300

#With all that we can tell the reactor to do a run.
run = reactor.run(scheme=scheme, init_conc=c0, run_time=t, temperature=T) 
#The input of reactor.run will depend on the type of reactor you are using.
#The output is an instance of Reactor.Run
#To see the contents of a run you can print it.
print('')
print(run)
#Reactor keeps track of runs by saving them to dict.
#By default they are named run 1, run 2, etc. To keep track you can give them custom names.
reactor.run(scheme=scheme, init_conc=c0, run_time=t, temperature=-273.15, name='my super cool run') 
print('')
print(reactor.runs['my super cool run'])
#If a run is in the way, it can be deleted.
print('')
print(reactor.runs.keys())
reactor.remove_run('my super cool run')
print(reactor.runs.keys())


#Let's test it on experimental data
#Let's load up preformatted experimental data from 
#Blackwood, Thomas Robert. A Study of the Reaction Between Hydrogen-sulfide and Nitrogen-dioxide in the Presence of Air. University of Michigan, 1970.
Blackwood_data_path = Path(__file__).parent.parent / "Blackwood_data.npy"
Blackwood_data = np.load(Blackwood_data_path, allow_pickle=True)

#We already have an instance of a batch reactor. 
#We need to define the state parameters for the experiment - including a reaction mechanism

#In his dissertation, Blackwood considers one net reaction 
# H2S + 3NO2 -> SO2 + 3NO + H2O
#with an empirical rate law
# r = k*[H2S]**0.725*[NO2]**1.83
#and rate constant
# k = 8.57e-5*np.exp(15.5e3/R/T)

#Lets turn this into a Reaction
reactions = [
	Reaction('H2S + 3NO2 -> SO2 + 3NO + H2O', rate_law='k*[H2S]^0.725*[NO2]^1.83', rate_constant=(8.57e-5,-15.5e3))
]
#Now we can create the model
model_1 = Scheme(reactions)
#In Blackwoods experiments, the concentration of NO2 is assumed constant, since it gets replenished by the reaction 2NO + O2 -> 2NO2 (where O2 is in huge excess)
#To achieve this we can set the stoichiometric coefficient of NO2 to 0. Then it will never get depleted.
model_1.set_stoichiometric_coefficient('NO2',0)
#This could have also be done for the original instance of the Reaction before creating the Scheme

#Let's also test out a second model that has three reactions
# H2S + NO2 -> S + NO + H2O					r = k*[H2S]*[NO2]					k = 2.79e-05
# H2S + 3NO2 -> SO2 + 3NO + H2O				r = k*[H2S]**0.5*[NO2]**(3/2)		k = 4.17*np.exp(-50e3/R*(1/T-1/298.15))
# 2NO + O2 -> 2NO2							r = k*[NO]**2*[O2]					k = 0.0012*np.exp(4406.42/R/T)
#Lets turn this into a Reaction
reactions = [
	Reaction('H2S + NO2 -> S + NO + H2O', rate_constant=2.79e-05),
	Reaction('H2S + 3NO2 -> SO2 + 3NO + H2O', rate_law='k*[H2S]^0.5*[NO2]**(3/2)', rate_constant=(0.0275,50e3,298.15)),
	Reaction('2NO + O2 -> 2NO2', rate_constant=(0.0012,-4406.42))
]
#Note that for two of the three reactions the rate law is as if they were elementary reactions.
#Therefore, we did not need to specify it.
#Now we can create the model
model_2 = Scheme(reactions)

#The molar concentration of oxygen in air is
O2 = 8.583552262
#The temperature is
T = 298.15

#Create a figure
plt.figure(figsize=(14, 15))

#For each dataset (initial H2S)
for cnt,set_ in enumerate(Blackwood_data):
	
	#For each subset (initial NO2)
	for NO20,X,Y in zip(set_['NO20'],set_['t'],set_['H2S']):
		#The initial concentrations are
		c0 = {
			'H2S': set_['H2S0']['mM'],
			'NO2': NO20['mM'],
			'O2': O2
		}
		t_max = max(X)*60
	
		#Plot the experimental data twice, once for each model
		for cnt2 in range(2):
			#Switch to subplot
			plt.subplot(2,2,1+cnt+2*cnt2)
			
			#Plot experimental data
			pnt = plt.plot(X,Y,'o--',label=f"{NO20['ppm']} ppm NO$_2$")
			
			#Add a label
			plt.ylabel(r'H$_2$S [mM]', fontsize=20)
		
		#Do a run and plot the first model
		plt.subplot(2,2,1+cnt)
		run = reactor.run(scheme=model_1, init_conc=c0, run_time=t_max, temperature=T)
		plt.plot(run.time/60,run.c['H2S'],lw=2,color=pnt[0].get_color())
		
		#Do a run and plot the second model
		plt.subplot(2,2,3+cnt)
		run = reactor.run(scheme=model_2, init_conc=c0, run_time=t_max, temperature=T)
		plt.plot(run.time/60,run.c['H2S'],lw=2,color=pnt[0].get_color())
	
	#Add labels and titles
	plt.subplot(2,2,1+cnt)
	plt.legend(frameon=False,fontsize=16)
	plt.title(f"{set_['H2S0']['ppm']} ppm H$_2$S", fontsize=20)
	
	plt.subplot(2,2,3+cnt)
	plt.xlabel(r'$t$ [min]', fontsize=20)

#Show
plt.show()

#Lets check out how many runs we accumulated
print('')
print(reactor)



