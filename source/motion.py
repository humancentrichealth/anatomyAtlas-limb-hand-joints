# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Compile passive index PIP pose witnesses from the retained bone chart."""
import author as m


def export():
    rows=m.draft()
    bank={}
    for side,angle in (("right",26.),("left",23.)):
        for state,degrees in (("rest",0.),("flexion",angle)):
            meshes=[]
            for name,rings in m.osteology.index_pose(side,degrees).items():
                key=f"{side}_{state}_{name.replace('-','_')}"
                meshes.append(m.loft(rows,key,rings))
            composite=m.merge(rows,f"{side}_{state}",meshes)
            token=composite+"_asset"
            rows.append(m.A.compile_mesh(token,composite,m.ASSET+f"#{side}-index-pip-{state}"))
            bank[f"motion/{side}-index-pip-{state}.10d"]=token
    return m.W.produce(m.RUN/"motion",m.A.file_bank(rows,bank))


if __name__=="__main__":
    print(export(),flush=True)
