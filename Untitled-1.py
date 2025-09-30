#load cobrapy
from cobra.io import read_sbml_model
from cobra import Reaction, Metabolite
#load P. putida Model
#does not include rhamnolipid pathways
model = read_sbml_model("C:/Users/Wanga/Downloads/iJN1463.xml")
#new Metabolites
#missing intermediates and products for the rhamnolipid biosynthesis pathway
haa = Metabolite('haa_c', name='HAA (3-(hydroxyalkanoyloxy)alkanoic acid)', compartment='c')
mono_rl = Metabolite('monoRL_c', name='Mono-rhamnolipid', compartment='c')
di_rl = Metabolite('diRL_c', name='Di-rhamnolipid', compartment='c')
#Acyl carrier protein ACP — needed for fatty acid processing in RhlA step
try:
    acp = model.metabolites.get_by_id('acp_c')
except KeyError:
    print("acp_c not found — creating it manually.")
    acp = Metabolite('acp_c', name='Acyl carrier protein', compartment='c')
    model.add_metabolites([acp])
#Fatty acid precursor for RhlA using β-hydroxydecanoyl-CoA
try:
    bhac_acp = model.metabolites.get_by_id('3hddcoa_c')
except KeyError:
    print("3hddcoa_c not found — creating dummy fatty acid precursor.")
    bhac_acp = Metabolite('3hddcoa_c', name='β-hydroxydecanoyl-ACP', compartment='c')
    model.add_metabolites([bhac_acp])
#sugar donor for RhlB/C dTDP-L-rhamnose
try:
    rhamnose = model.metabolites.get_by_id('tdp_L_rhamnose_c')
except KeyError:
    print("tdp_L_rhamnose_c not found — creating it manually.")
    rhamnose = Metabolite(
        'tdp_L_rhamnose_c',
        name='dTDP-L-rhamnose',
        formula='C16H26N3O16P2',
        compartment='c'
    )
    model.add_metabolites([rhamnose])
#Byproduct of sugar transfer reactions
try:
    dtdp = model.metabolites.get_by_id('dtdp_c')
except KeyError:
    print("dtdp_c not found — creating it manually.")
    dtdp = Metabolite(
        'dtdp_c',
        name='dTDP',
        formula='C10H15N2O11P2',
        compartment='c'
    )
    model.add_metabolites([dtdp])
#define Rhamnolipid Pathway Reactions
#realistic biochemical reactions based on published rhamnolipid biosynthesis steps
#RhlA Condenses 2 fatty acid chains into HAA
rhlA = Reaction('RHL_A')
rhlA.name = 'HAA synthesis via RhlA'
rhlA.lower_bound = 0
rhlA.upper_bound = 1000
rhlA.add_metabolites({
    bhac_acp: -2,  #consumes 2 fatty acid-CoA
    acp: 2,        #releases ACP
    haa: 1         #produces HAAfatty acid dimer, essentially two β-hydroxy fatty acids joined together. It’s the direct precursor to rhamnolipids. Synthesized by the enzyme RhlA.
})
#RhlB rhamnose to HAA to make mono-rhamnolipid
rhlB = Reaction('RHL_B')
rhlB.name = 'Mono-rhamnolipid synthesis via RhlB'
rhlB.lower_bound = 0
rhlB.upper_bound = 1000
rhlB.add_metabolites({
    haa: -1,
    rhamnose: -1,
    dtdp: 1,
    mono_rl: 1
})
# RhlC adds a second rhamnose to make di-rhamnolipid
rhlC = Reaction('RHL_C')
rhlC.name = 'Di-rhamnolipid synthesis via RhlC'
rhlC.lower_bound = 0
rhlC.upper_bound = 1000
rhlC.add_metabolites({
    mono_rl: -1,
    rhamnose: -1,
    dtdp: 1,
    di_rl: 1
})
#Pathway to Model
#extend P. putida genome-scale model with new synthetic reactions
model.add_metabolites([haa, mono_rl, di_rl])
model.add_reactions([rhlA, rhlB, rhlC])
#Run FBA
#objective: Simulate carbon flux to see if system prioritizes rhamnolipid production
model.objective = 'RHL_C'  # Maximize di-rhamnolipid synthesis
solution = model.optimize()
#output Rhamnolipid Pathway Flux
#observe how carbon is being directed into synthetic production
print(f"\nObjective value (di-rhamnolipid flux): {solution.objective_value:.4f} mmol/gDW/hr\n")
for rxn_id in ['RHL_A', 'RHL_B', 'RHL_C']:
    rxn = model.reactions.get_by_id(rxn_id)
    print(f"{rxn.id} ({rxn.name}): {solution.fluxes[rxn.id]:.4f} mmol/gDW/hr")
#check how rhamnolipid affects carbon input/output
#print some native fluxes to assess system-wide impact
print("\nCarbon flux impact (example reactions):")
print("Glucose uptake (EX_glc__D_e):", solution.fluxes.get('EX_glc__D_e', 'not found'))
print("Biomass production (BIOMASS_PPUTIDA):", solution.fluxes.get('BIOMASS_PPUTIDA', 'not found'))

from cobra.io import write_sbml_model, save_json_model

# Save to SBML
write_sbml_model(model, "engineered_putida.xml")

# Save to JSON (for Escher/Fluxer)
save_json_model(model, "engineered_putida.json")

import os
print("Saved SBML to:", os.path.abspath("engineered_putida.xml"))



