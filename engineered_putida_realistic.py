from cobra.io import read_sbml_model, write_sbml_model, save_json_model
from cobra import Reaction, Metabolite

# Load the base model (iJN1463 for Pseudomonas putida)
model = read_sbml_model("C:/Users/Wanga/Downloads/iJN1463.xml")
# === METABOLITES ===

# Rhamnolipid pathway intermediates
haa = Metabolite('haa_c', name='HAA (3-(hydroxyalkanoyloxy)alkanoic acid)', compartment='c')
mono_rl = Metabolite('monoRL_c', name='Mono-rhamnolipid', compartment='c')
di_rl = Metabolite('diRL_c', name='Di-rhamnolipid', compartment='c')
bhac_acp = Metabolite('3hddcoa_c', name='β-hydroxydecanoyl-ACP', compartment='c')
rhamnose = Metabolite('tdp_L_rhamnose_c', name='dTDP-L-rhamnose', compartment='c')
dtdp = Metabolite('dtdp_c', name='dTDP', formula='C10H15N2O11P2', compartment='c')

# Add missing intermediate metabolites for precursor synthesis
malACP = Metabolite('malACP_c', name='Malonyl-ACP', compartment='c')
accoa = model.metabolites.get_by_id('accoa_c')
nadph = model.metabolites.get_by_id('nadph_c')
nadp = model.metabolites.get_by_id('nadp_c')
g6p = model.metabolites.get_by_id('g6p_c')
glc1p = Metabolite('g1p_c', name='Glucose-1-phosphate', compartment='c')
dtmp = Metabolite('dtmp_c', name='dTMP', compartment='c')
atp = model.metabolites.get_by_id('atp_c')
adp = model.metabolites.get_by_id('adp_c')
dttp = Metabolite('dttp_c', name='dTTP', formula='C10H17N2O14P3', compartment='c')
ppi = model.metabolites.get_by_id('ppi_c')
nadh = model.metabolites.get_by_id('nadh_c')

# dTDP-rhamnose intermediates
dtdp_glc = Metabolite('dtdp_glucose_c', name='dTDP-glucose', compartment='c')
dtdp_kdg = Metabolite('dtdp_4keto6dglucose_c', name='dTDP-4-keto-6-deoxyglucose', compartment='c')
dtdp_ketone = Metabolite('dtdp_4keto_rhamnose_c', name='dTDP-4-keto-rhamnose', compartment='c')

# === REACTIONS ===

# 1. Fatty acid precursor synthesis for RhlA
fabg = Reaction('FABG')
fabg.name = 'β-hydroxydecanoyl-ACP synthesis (FabG-like)'
fabg.lower_bound = 0
fabg.upper_bound = 1000
fabg.add_metabolites({
    accoa: -1,
    malACP: -1,
    nadph: -1,
    bhac_acp: 1,
    nadp: 1
})

# 2. PGM (G6P to G1P)
pgm = Reaction('PGM')
pgm.name = 'Phosphoglucomutase (G6P to G1P)'
pgm.lower_bound = 0
pgm.upper_bound = 1000
pgm.add_metabolites({
    g6p: -1,
    glc1p: 1
})

# 3. TMPK (dTMP to dTTP)
tmpk = Reaction('TMPK')
tmpk.name = 'dTTP synthesis from dTMP'
tmpk.lower_bound = 0
tmpk.upper_bound = 1000
tmpk.add_metabolites({
    dtmp: -1,
    atp: -2,
    dttp: 1,
    adp: 2
})

# 4. rmlA–D: dTDP-L-rhamnose synthesis
rmlA = Reaction('RMLA')
rmlA.name = 'Glucose-1P + dTTP → dTDP-glucose'
rmlA.lower_bound = 0
rmlA.upper_bound = 1000
rmlA.add_metabolites({
    glc1p: -1,
    dttp: -1,
    dtdp_glc: 1,
    ppi: 1
})

rmlB = Reaction('RMLB')
rmlB.name = 'dTDP-glucose → dTDP-4-keto-6-deoxyglucose'
rmlB.lower_bound = 0
rmlB.upper_bound = 1000
rmlB.add_metabolites({
    dtdp_glc: -1,
    nadp: -1,
    dtdp_kdg: 1,
    nadh: 1
})

rmlC = Reaction('RMLC')
rmlC.name = 'Isomerization to dTDP-4-keto-rhamnose'
rmlC.lower_bound = 0
rmlC.upper_bound = 1000
rmlC.add_metabolites({
    dtdp_kdg: -1,
    dtdp_ketone: 1
})

rmlD = Reaction('RMLD')
rmlD.name = 'Reduction to dTDP-L-rhamnose'
rmlD.lower_bound = 0
rmlD.upper_bound = 1000
rmlD.add_metabolites({
    dtdp_ketone: -1,
    nadph: -1,
    rhamnose: 1,
    nadp: 1
})

# 5. Rhamnolipid synthesis reactions
rhlA = Reaction('RHL_A')
rhlA.name = 'HAA synthesis via RhlA'
rhlA.lower_bound = 0
rhlA.upper_bound = 1000
rhlA.add_metabolites({
    bhac_acp: -2,
    haa: 1
})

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

# Add everything to the model
model.add_metabolites([haa, mono_rl, di_rl, bhac_acp, rhamnose, dtdp, malACP, glc1p, dtmp, dttp,
                       dtdp_glc, dtdp_kdg, dtdp_ketone])
model.add_reactions([fabg, pgm, tmpk, rmlA, rmlB, rmlC, rmlD, rhlA, rhlB, rhlC])

# Set the objective and run FBA
model.objective = 'RHL_C'
solution = model.optimize()

# Save the model
write_sbml_model(model, "engineered_putida_realistic.xml")
save_json_model(model, "engineered_putida_realistic.json")

print(f"Objective value (di-rhamnolipid flux): {solution.objective_value:.4f}")
for rxn_id in ['RHL_A', 'RHL_B', 'RHL_C']:
    print(f"{rxn_id}: {solution.fluxes.get(rxn_id, 0):.4f} mmol/gDW/hr")

from cobra.flux_analysis import find_blocked_reactions

blocked = find_blocked_reactions(model)

for r in ['RHL_A', 'RHL_B', 'RHL_C', 'RMLA', 'RMLB', 'RMLC', 'RMLD', 'FABG']:
    print(f"{r} is blocked? {'Yes' if r in blocked else 'No'}")

