import tempfile,unittest
from pathlib import Path
from reorder_sheet import align

class CheckAlignment(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.c,self.m,self.o,self.ref=[Path(self.tmp.name)/(x+'.tsv') for x in ('c','m','o','ref')]
        self.c.write_text('gene_id\t001\t009\n')
        self.h='sample_id\tcondition\tbatch\textra\n'
        self.a='001\tT\tB1\tleft\n'
        self.b='009\tU\tB1\tright\n'
        self.m.write_text(self.h+self.b+self.a)
        self.ref.write_text(self.h+self.a+self.b)
    def test_roundtrip(self):
        self.assertEqual(align(self.c,self.m,self.o,self.ref),2)
        self.assertEqual(self.o.read_text(),self.ref.read_text())
        self.assertEqual(self.m.read_text(),self.h+self.b+self.a)
    def test_exclusive(self):
        self.o.write_text('Existing note')
        with self.assertRaises(FileExistsError):align(self.c,self.m,self.o)
        self.assertEqual(self.o.read_text(),'Existing note')
    def test_one_disagreement(self):
        self.ref.write_text(self.h+self.a.replace('\tT','\tU')+self.b)
        with self.assertRaises(ValueError):align(self.c,self.m,self.o,self.ref)
        self.assertFalse(self.o.exists())
    def test_invalid_rows(self):
        for row in [self.a,'',self.b.replace('009',' 009'),self.b.replace('009','007'),
                    self.b.replace('009',''),self.b.replace('009','009\u200b'),self.b.replace('B1','')]:
            self.m.write_text(self.h+self.a+row,encoding='utf8')
            with self.assertRaises(ValueError):align(self.c,self.m,self.o)
            self.assertFalse(self.o.exists())
    def test_header(self):
        self.c.write_text('gene_id\t001\t001\n')
        with self.assertRaises(ValueError):align(self.c,self.m,self.o)
        self.assertFalse(self.o.exists())

if __name__=='__main__':unittest.main()
