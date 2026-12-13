from pathlib import Path
import json,base64,csv
p=Path(__file__).parent
base=p/'evidence'
def get(name):
    return list(csv.DictReader((base/name).open()))
s=get('sandia_readback.csv');s=[{k:(round(float(v),6) if k in ['MAE_W','regret_W_slot'] else v) for k,v in r.items()} for r in s]
i=get('infinity_loss_readback.csv');i=[{k:(round(float(v),6) if k not in ['representation','model'] else v) for k,v in r.items() if k in ['representation','model','ordered_MAE_N','ordered_MAE_RC','own_assigned_MAE_N','own_assigned_MAE_RC','fixed_N_MAE_regret_N','fixed_N_MAE_regret_RC','fixed_N_MSE_regret_N','fixed_N_MSE_regret_RC']} for r in i]
head='const EXAMPLES='+ (p/'examples.json').read_text().strip()+';\nconst EXCEL_B64='+json.dumps(base64.b64encode((p/'PV_EL_Example.xlsx').read_bytes()).decode())+';\nconst EVIDENCE='+json.dumps({'sandia':s,'infinity':i})+';'
html=(p/'app_template.html').read_text().replace('/*EXAMPLES*/',head).replace('/*CORE*/',(p/'toolkit_core.js').read_text()).replace('/*INSPECTION*/','const InspectionCore = (()=>{\n'+(p/'inspection_core.js').read_text()+'\nreturn {solve};})();\nconst solve = InspectionCore.solve;').replace('/*UI*/',(p/'app_ui.js').read_text())
(p/'PV_EL_Inspection_Toolkit.html').write_text(html)
print(len(html), 'characters')
