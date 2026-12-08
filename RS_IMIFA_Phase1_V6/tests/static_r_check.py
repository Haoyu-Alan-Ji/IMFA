"""Conservative lexical bracket check; not an R parser or execution test."""
from pathlib import Path
root=Path(__file__).resolve().parents[1]
for file in [*root.joinpath('R').glob('*.R'),*root.glob('*.R'),*root.joinpath('tests').glob('*.R')]:
 text=file.read_text()
 state='code'; stack=[]; i=0; line=1
 while i<len(text):
  c=text[i]
  if c=='\n':
   line+=1
   if state=='comment':state='code'
   i+=1;continue
  if state=='comment':i+=1;continue
  if state in ['"',"'",'`']:
   if c=='\\':i+=2;continue
   if c==state:state='code'
   i+=1;continue
  if c in ['"',"'",'`']:state=c;i+=1;continue
  if c=='#':state='comment';i+=1;continue
  if c in '([{':stack.append((c,line))
  if c in ')]}':
   if not stack or ')]}'.index(c) != '([{'.index(stack[-1][0]):
    raise AssertionError(f'{file}:{line}: unmatched {c}, stack tail {stack[-2:]}')
   stack.pop()
  i+=1
 assert state in ('code','comment'),(file,state)
 assert not stack,(file,stack[-5:])
 print('PASS lexical balance:',file.relative_to(root))
