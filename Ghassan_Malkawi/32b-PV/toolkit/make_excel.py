from artifact_tool import Workbook, SpreadsheetFile
import json
from pathlib import Path
P=Path(__file__).parent
examples=json.loads((P/'examples.json').read_text())
w=Workbook.create()
for name, rows in examples.items():
    s=w.worksheets.add(name)
    r=s.get_range_by_indexes(0,0,len(rows),len(rows[0]));r.values=rows
    h=s.get_range_by_indexes(0,0,1,len(rows[0]));h.format={'fill':'#164E63','font':{'bold':True,'color':'#FFFFFF'},'row_height':27,'wrap_text':True,'vertical_alignment':'center'}
    r.format.column_width=23
    r.format.row_height=21
    h.format.row_height=32
    s.freeze_panes.freeze_rows(1)
    s.get_range_by_indexes(1,0,len(rows)-1,1).format.font.bold=True
    s.get_range_by_indexes(1,1,len(rows)-1,len(rows[0])-1).format.font.color='#155E75'
    s.get_range_by_indexes(1,1,len(rows)-1,len(rows[0])-1).set_number_format('0.######')
s=w.worksheets.add('Instructions')
rows=[['PV-EL Inspection Toolkit','Synthetic inputs only — not experimental data'],['1. Choose the task in the HTML app','Use the matching worksheet name exactly as shown.'],['2. Replace sample values','Keep the column headers; paste numeric values, not formulas.'],['3. Save as .xlsx','Import the workbook in the selected task. CSV also works.'],['Paired_loss','One row per paired observation. All powers in one unit (W or percentage points).'],['Model_comparison','Positive relative weights. Repeated physical pairs must share pair_id.'],['View_budget','ambiguous = 1 if unresolved, otherwise 0. Equal cost, complete reveal, independent feasible actions.'],['Inspection','Signed deficit estimate and nonnegative absolute error radius in W; choose K and tolerance in the app.'],['RA1_fixed','Fixed incumbent forecast and Cartesian truth intervals.'],['RA2_pair','Exactly two observations. Perfect scalar reveals, with reassignment permitted.'],['RA2_weighted','Fixed incumbent, exact zero regret; actual must be within bounds. Known coordinates have zero cost.'],['Scope','Independent extensions are research-only, not validated EL acquisition or field inspection rules.']]
s.get_range(f'A1:B{len(rows)}').values=rows
s.get_range('A1:B1').format={'fill':'#164E63','font':{'bold':True,'color':'#FFFFFF'},'row_height':28}
s.get_range(f'A1:A{len(rows)}').format.column_width=32;s.get_range(f'B1:B{len(rows)}').format.column_width=85;s.get_range(f'A2:B{len(rows)}').format.wrap_text=True;s.get_range(f'A2:B{len(rows)}').format.row_height=36
SpreadsheetFile.export_xlsx(w).save(str(P/'PV_EL_Example.xlsx'))
print('Workbook sheets:',len(examples)+1)
