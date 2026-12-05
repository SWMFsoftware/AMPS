"""Compatibility wire format for the independent temporal study and FWE25 driver."""
from pathlib import Path


def write_deck(fixture, name, target):
    if fixture['schema']!='A5-W1-E1-v1' or name not in ('W1','E1'):
        raise ValueError('unknown shared-orbit fixture')
    c=fixture['constants']
    f=fixture['fixtures'][name]
    edges=f['k_edges_per_m']
    waves=f['magnetic_J_in_increasing_k']
    if len(edges)!=len(waves)+1 or len(waves)!={'W1':1,'E1':2}[name]:
        raise ValueError('incorrect spectral layout')
    scalars=[c[k] for k in ('mass_kg','charge_C','light_m_s','B0_T','alfven0_m_s',
                            'permeability_H_m','volume0_m3','represented_protons')]
    scalars+=fixture['parallel_perpendicular_kg_m_s']
    scalars+=[fixture['stops_pitch'][0],fixture['start_pitch'],fixture['stops_pitch'][1],
              fixture['quantum_J'],*fixture['times_s']]
    Path(target).write_text(fixture['schema']+'\n'+' '.join(map(repr,scalars))+'\n'+
                            str(len(waves))+'\n'+' '.join(map(repr,edges))+'\n'+
                            ' '.join(map(repr,waves))+'\n')
