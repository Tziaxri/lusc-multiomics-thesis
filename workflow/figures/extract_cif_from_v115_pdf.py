"""Recover the Aalen-Johansen curves of thesis v11.5 Figure 4.5a from its vector PDF (the CDR workbook is not in the bundle)."""
import fitz, sys, numpy as np, pandas as pd
pg=fitz.open(sys.argv[1])[0]
W=[w for w in pg.get_text('words')]
paths=[]
for d in pg.get_drawings():
    n=sum(1 for i in d['items'] if i[0]=='l')
    if n>40 and d['type']=='s': paths.append(d); print(n, [round(c,2) for c in d['color']], [round(v,1) for v in d['rect']])
# axis calibration from tick labels
f=[(w[4],(w[0]+w[2])/2,(w[1]+w[3])/2) for w in W if w[0]<fitz.open(sys.argv[1])[0].rect.width*0.36 and w[1]<pg.rect.height*0.5]
print(f[:30])
ticks=[d for d in pg.get_drawings() if d['rect'].width<4 and d['rect'].height<4 and d['rect'].x0<200 and d['rect'].y0<200]
print([(round(d['rect'].x0,2),round(d['rect'].x1,2),round(d['rect'].y0,2),round(d['rect'].y1,2)) for d in ticks][:20])
