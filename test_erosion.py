import unittest
from erosion import depth, fluence


class TestErosion(unittest.TestCase):
    def test_units(self):
        self.assertAlmostEqual(depth(1e21, 'Kapton H'), 30)
        self.assertAlmostEqual(depth(1e21, 'FEP'), 2)
        self.assertAlmostEqual(depth(1e21, 'PEEK', 5), 149.5)

    def test_regression(self):
        self.assertAlmostEqual(depth(fluence(500, 140), 'Kapton H', 5), 75.74307, places=4)

    def test_mixed_threshold(self):
        average = (fluence(500, 70) + fluence(500, 210))/2
        self.assertLess(depth(fluence(500,140), 'Kapton H', 3),50)
        self.assertGreater(depth(average, 'Kapton H', 3),50)
