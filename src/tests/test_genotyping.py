from unittest import TestCase

from sniffles.genotyping import DeletionGenotyper
from tests.common import get_config, get_svcall


class TestGenotypeLikelihoods(TestCase):
    """
    Genotype, GQ and GT filter from the number of supporting reads and the coverage
    """
    def _genotype(self, support: int, coverage: int, *args):
        svcall = get_svcall(svtype='DEL', svlen=-1000, support=support, genotypes={})
        svcall.coverage_start = svcall.coverage_center = svcall.coverage_end = coverage
        DeletionGenotyper(svcall, get_config(*args), (None, None)).calculate()
        a, b, gq, *_ = svcall.genotypes[0]
        return (a, b), gq, svcall.filter

    def test_HomozygousHighCoverage(self):
        """
        0.05 ** 249 is too small for a float, but the call still has to pass the GT filter
        """
        for coverage in (100, 248, 249, 250, 300, 3000):
            with self.subTest(coverage=coverage):
                self.assertEqual(self._genotype(coverage, coverage), ((1, 1), 60, 'PASS'))

    def test_HomozygousLowGenotypeError(self):
        """
        Lower values of --genotype-error reach the float limit at lower coverage
        """
        self.assertEqual(self._genotype(120, 120, '--genotype-error', '0.001'), ((1, 1), 60, 'PASS'))
        self.assertEqual(self._genotype(30, 30, '--genotype-error', '0'), ((1, 1), 60, 'PASS'))

    def test_OtherGenotypes(self):
        self.assertEqual(self._genotype(150, 300), ((0, 1), 60, 'PASS'))
        self.assertEqual(self._genotype(3, 300), ((0, 0), 60, 'GT'))
        self.assertEqual(self._genotype(7, 30), ((0, 1), 5, 'PASS'))
        self.assertEqual(self._genotype(6, 30), ((0, 0), 6, 'GT'))
