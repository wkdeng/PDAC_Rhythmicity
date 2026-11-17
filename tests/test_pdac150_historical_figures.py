import tempfile
import unittest
from pathlib import Path

@unittest.skipUnless(__import__('importlib').util.find_spec('PIL') and __import__('importlib').util.find_spec('pypdf'), 'requires figure runtime')
class HistoricalFigureLabelTests(unittest.TestCase):
 def test_appends_footer_without_changing_plot_extent(self):
  from PIL import Image
  from reportlab.pdfgen import canvas
  from pypdf import PdfReader
  from scripts.pdac150_historical_figures import FOOTER_LINES, label_historical_pair
  with tempfile.TemporaryDirectory() as temporary:
   root=Path(temporary); png=root/'a.png'; pdf=root/'a.pdf'; Image.new('RGB',(300,200),'red').save(png,dpi=(300,300)); c=canvas.Canvas(str(pdf),pagesize=(72,72)); c.drawString(5,5,'PLOT'); c.save()
   meta=label_historical_pair(png,pdf); self.assertEqual(Image.open(png).crop((0,0,300,200)).getpixel((0,0)),(255,0,0)); self.assertGreater(Image.open(png).height,200)
   text=''.join(page.extract_text() or '' for page in PdfReader(str(pdf)).pages); self.assertIn('PLOT',text); self.assertTrue(all(line in text for line in FOOTER_LINES)); self.assertEqual(meta['footer_height_mm'],8.0)
