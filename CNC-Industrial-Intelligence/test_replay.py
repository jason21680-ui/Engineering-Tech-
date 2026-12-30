import unittest
from replay import replay

class ReplayTests(unittest.TestCase):
    a = dict(seq=1,time=10,state="alarm")
    b = dict(seq=2,time=20,state="running")

    def test_replayed(self):
        self.assertEqual(replay([self.b,self.a,self.a],20),("running",1))

    def test_gap(self):
        self.assertEqual(replay([self.a],80),("unknown",1))

    def test_redaction(self):
        with self.assertRaises(ValueError):
            replay([dict(self.a, program="demo")],20)

    def test_conflict(self):
        with self.assertRaises(ValueError):
            replay([self.a,dict(self.a,state="idle")],20)

    def test_recurrence(self):
        self.assertEqual(replay([self.a,self.b,dict(self.a,seq=3,time=21)],21),("alarm",2))
