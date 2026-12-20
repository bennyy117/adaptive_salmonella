import os, sys
from pathlib import Path
import win32com.client
ROOT = Path(r"C:/Users/naryl/Downloads/salmonella/salmonella")
n = sys.argv[1]
out = str(ROOT / f"slides/_r{n}"); os.makedirs(out, exist_ok=True)
app = win32com.client.Dispatch("PowerPoint.Application")
pres = app.Presentations.Open(str(ROOT / f"slides/{sys.argv[2]}"), WithWindow=False)
pres.SaveCopyAs(out + "\\d.png", 18); pres.Close(); app.Quit()
print("render", len(os.listdir(out + "\\d")), "slide")
