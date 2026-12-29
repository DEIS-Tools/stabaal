import unittest

import stabaal


class CompressionTests(unittest.TestCase):
    def test_ghz(self):
        for level in range(3):
            for sim in (
                stabaal.Simulator(3, compression_level=level),
                stabaal.InverseTableau(3, compression_level=level),
                stabaal.Simulator(3, stabaal.InverseTableau, compression_level=level),
            ):
                with self.subTest(level=level):
                    sim.h(0)
                    sim.cx(0, 1)
                    sim.cx(0, 2)
                    sim.discard(1)
                    sim.discard(2)
                    # The tableau prints two generators per hidden slot.
                    self.assertEqual(repr(sim).count("[p]") // 2, 2 if level == 0 else 1)
                    self.assertFalse(sim.is_deterministic_measure_z(0))
                    self.assertTrue(sim.postselect_x(0, True))
                    # At level 0 the two hidden qubits now form a Bell pair.
                    self.assertEqual(repr(sim).count("[p]") // 2, 2 if level == 0 else 0)

    def test_invalid_level(self):
        for constructor in (stabaal.InverseTableau, stabaal.Simulator):
            for level in (-1, 3, 256):
                with self.assertRaises(ValueError):
                    constructor(1, compression_level=level)

    def test_custom_backend(self):
        def basic_backend(n):
            return n

        self.assertEqual(stabaal.Simulator(3, basic_backend), 3)
        self.assertEqual(stabaal.Simulator(3, basic_backend, compression_level=0), 3)
        with self.assertRaises(TypeError):
            stabaal.Simulator(3, basic_backend, compression_level=1)

        def backend(n, *, compression_level):
            return n, compression_level

        self.assertEqual(stabaal.Simulator(3, backend, compression_level=2), (3, 2))


if __name__ == "__main__":
    unittest.main()
