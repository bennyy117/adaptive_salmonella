import os
from pathlib import Path
import win32com.client
ROOT = Path(__file__).resolve().parents[2]
src = str(ROOT / "slides/114_censored_mic_vi.pptx"); out = str(ROOT / "slides/_render114")
os.makedirs(out, exist_ok=True)
app = win32com.client.Dispatch("PowerPoint.Application")
pres = app.Presentations.Open(src, WithWindow=False)
pres.SaveCopyAs(out + "\\deck.png", 18); pres.Close(); app.Quit()
print("da render", len(os.listdir(out + "\\deck")), "slide")
