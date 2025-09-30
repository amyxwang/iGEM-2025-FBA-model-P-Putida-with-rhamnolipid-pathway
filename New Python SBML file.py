# Load cobrapy and model
from cobra.io import read_sbml_model, write_sbml_model, save_json_model
from cobra import Reaction, Metabolite
from cobra.flux_analysis import find_blocked_reactions
import os

# Load P. putida genome-scale model (iJN1463)
model = read_sbml_model("C:/Users/Wanga/Downloads/iJN1463.xml")

# === Define new metabolites for rhamnolipid biosynthesis ===
haa = Metabolite('haa_c', name='HAA (3-(hydroxyalkanoyloxy)alkanoic acid)', compartment='c')
mono_rl = Metabolite('monoRL_c', name='Mono-rhamnolipid', compartment='c')
di_rl = Metabolite('diRL_c', name='Di-rhamnolipid', compartment='c')

# Ensure key precursors exist or add them
try:
    acp = model.metabolites.get_by_id('acp_c')
except KeyError:
    acp = Metabolite('acp_c', name='Acyl carrier protein', compartment='c')
    model.add_metabolites([acp])

try:
    bhac_acp = model.metabolites.get_by_id('3hddcoa_c')
except KeyError:
    bhac_acp = Metabolite('3hddcoa_c', name='β-hydroxydecanoyl-ACP', compartment='c')
    model.add_metabolites([bhac_acp])

try:
    rhamnose = model.metabolites.get_by_id('tdp_L_rhamnose_c')
except KeyError:
    rhamnose = Metabolite('tdp_L_rhamnose_c', name='dTDP-L-rhamnose', formula='C16H26N3O16P2', compartment='c')
    model.add_metabolites([rhamnose])

try:
    dtdp = model.metabolites.get_by_id('dtdp_c')
except KeyError:
    dtdp = Metabolite('dtdp_c', name='dTDP', formula='C10H15N2O11P2', compartment='c')
    model.add_metabolites([dtdp])

# === Add rmlA-D pathway for dTDP-L-rhamnose biosynthesis ===
# Precursors
glc1p = model.metabolites.get_by_id('g1p_c')  # glucose-1-phosphate
dttp = model.metabolites.get_by_id('dttp_c')  # dTTP
ppi = model.metabolites.get_by_id('ppi_c')    # pyrophosphate
nadp = model.metabolites.get_by_id('nadp_c')
nadh = model.metabolites.get_by_id('nadh_c')
nadph = model.metabolites.get_by_id('nadph_c')

# Intermediates
dtdp_glc = Metabolite('dtdp_glucose_c', name='dTDP-glucose', compartment='c')
dtdp_kdg = Metabolite('dtdp_4keto6dglucose_c', name='dTDP-4-keto-6-deoxyglucose', compartment='c')
dtdp_ketone = Metabolite('dtdp_4keto_rhamnose_c', name='dTDP-4-keto-rhamnose', compartment='c')

# rmlA
rmlA = Reaction('RMLA')
rmlA.name = 'rmlA - glucose-1P + dTTP -> dTDP-glucose'
rmlA.add_metabolites({glc1p: -1, dttp: -1, dtdp_glc: 1, ppi: 1})

# rmlB
rmlB = Reaction('RMLB')
rmlB.name = 'rmlB - dTDP-glucose -> dTDP-4-keto-6-deoxyglucose'
rmlB.add_metabolites({dtdp_glc: -1, nadp: -1, dtdp_kdg: 1, nadh: 1})

# rmlC
rmlC = Reaction('RMLC')
rmlC.name = 'rmlC - isomerization to dTDP-4-keto-rhamnose'
rmlC.add_metabolites({dtdp_kdg: -1, dtdp_ketone: 1})

# rmlD
rmlD = Reaction('RMLD')
rmlD.name = 'rmlD - reduction to dTDP-L-rhamnose'
rmlD.add_metabolites({dtdp_ketone: -1, nadph: -1, rhamnose: 1, nadp: 1})

model.add_metabolites([dtdp_glc, dtdp_kdg, dtdp_ketone])
model.add_reactions([rmlA, rmlB, rmlC, rmlD])

# === Define rhamnolipid pathway reactions ===
# RhlA
rhlA = Reaction('RHL_A')
rhlA.name = 'HAA synthesis via RhlA'
rhlA.lower_bound = 0
rhlA.upper_bound = 1000
rhlA.add_metabolites({bhac_acp: -2, acp: 2, haa: 1})

# RhlB
rhlB = Reaction('RHL_B')
rhlB.name = 'Mono-rhamnolipid synthesis via RhlB'
rhlB.lower_bound = 0
rhlB.upper_bound = 1000
rhlB.add_metabolites({haa: -1, rhamnose: -1, dtdp: 1, mono_rl: 1})

# RhlC
rhlC = Reaction('RHL_C')
rhlC.name = 'Di-rhamnolipid synthesis via RhlC'
rhlC.lower_bound = 0
rhlC.upper_bound = 1000
rhlC.add_metabolites({mono_rl: -1, rhamnose: -1, dtdp: 1, di_rl: 1})

# Add metabolites and reactions to the model
model.add_metabolites([haa, mono_rl, di_rl])
model.add_reactions([rhlA, rhlB, rhlC])

# === Run FBA ===
model.objective = 'RHL_C'
solution = model.optimize()

print(f"\nObjective value (di-rhamnolipid flux): {solution.objective_value:.4f} mmol/gDW/hr\n")
for rxn_id in ['RHL_A', 'RHL_B', 'RHL_C']:
    rxn = model.reactions.get_by_id(rxn_id)
    print(f"{rxn.id} ({rxn.name}): {solution.fluxes[rxn.id]:.4f} mmol/gDW/hr")

# Optional: check for blocked reactions
blocked = find_blocked_reactions(model)
print(f"\nBlocked reactions: {len(blocked)}")

# === Save model ===
write_sbml_model(model, "engineered_putida.xml")
save_json_model(model, "engineered_putida.json")
print("Saved SBML to:", os.path.abspath("engineered_putida.xml"))

print("g1p_c:", model.metabolites.get_by_id("g1p_c").reactions)
print("dttp_c:", model.metabolites.get_by_id("dttp_c").reactions)
print("3hddcoa_c:", model.metabolites.get_by_id("3hddcoa_c").reactions)
from cobra import Reaction

# Add demand reactions to test precursor availability
for met_id in ['tdp_L_rhamnose_c', '3hddcoa_c']:
    met = model.metabolites.get_by_id(met_id)
    test_rxn = Reaction(f'DM_{met_id}')
    test_rxn.name = f'Demand for {met.name}'
    test_rxn.lower_bound = 0
    test_rxn.upper_bound = 1000
    test_rxn.add_metabolites({met: -1})
    model.add_reactions([test_rxn])

# Set objective to demand reaction and re-run FBA
model.objective = 'DM_tdp_L_rhamnose_c'
print("Testing rhamnose precursor flux:")
print(model.optimize().objective_value)

model.objective = 'DM_3hddcoa_c'
print("Testing fatty acid precursor flux:")
print(model.optimize().objective_value)
blocked = find_blocked_reactions(model)
for r in ['RMLA', 'RMLB', 'RMLC', 'RMLD', 'RHL_A', 'RHL_B', 'RHL_C']:
    print(f"{r} blocked? {'Yes' if r in blocked else 'No'}")
