"""python -m unittest test_paket (internet gerekmez)"""
import unittest
import numpy as np
import paket as p


class Test(unittest.TestCase):
    @classmethod
    def setUpClass(c): c.g = p.Gauss(p.KUTU)

    def nokta(s):
        r = [i for i in range(2 * 1280) if s.g.ilk <= s.g.bas[i] < s.g.son]
        return np.concatenate([np.full(s.g.nx[i], s.g.enlem[i]) for i in r]), np.concatenate([np.arange(s.g.nx[i]) * 360 / s.g.nx[i] for i in r])

    def test_izgara(s):
        s.assertEqual(int(s.g.bas[-1]), 6599680)
        en, bo = s.nokta()
        for adim in (.1, .3):
            x, y = p.kafes(adim); i, w = s.g.agirlik(x, y); X, Y = np.meshgrid(x, y)
            s.assertGreaterEqual(i.min(), 0); s.assertLess(i.max(), len(en))
            np.testing.assert_allclose(w.sum(0), 1)
            np.testing.assert_allclose((en[i] * w).sum(0), Y.ravel(), atol=1e-6)   # yer doğru: enlem ve boylam geri okunur
            np.testing.assert_allclose((bo[i] * w).sum(0), X.ravel(), atol=1e-6)

    def test_gidis_donus(s):
        en, bo = s.nokta(); n = len(en); v = []
        for i in range(p.SAAT + 1):
            v.append({'temperature_2m': (en - 40) * 3 + i * .1, 'precipitation': np.full(n, 4. if i == 5 else 0), 'snowfall_water_equivalent': np.where((i == 5) & (bo > 35), 4., 0),
                      'cape': np.full(n, 500.), 'wind_u_component_10m': np.full(n, 5.), 'wind_v_component_10m': np.full(n, -5.), 'wind_gusts_10m': np.full(n, float(i % 20))})
        b, c = p.ac(p.paketle(1000 * 3600, v, s.g))
        s.assertEqual(b['z0'], (1000 + p.ILK) * 3600)
        s.assertAlmostEqual(c['y'][4, 10, 5], 4, delta=.1)      # yağış bir satır geri: 5. dosya 4. saatte düşen
        s.assertEqual(c['y'][5].max(), 0); s.assertEqual(c['y'][4, 10, -5], 0)
        s.assertAlmostEqual(c['k'][4, 10, -5], 2.8, delta=.1); s.assertEqual(c['k'][4, 10, 5], 0)
        s.assertAlmostEqual(c['t'][0, -1, 0], (p.KUTU[3] - 40) * 3, delta=.3)
        s.assertAlmostEqual(c['u'][3, 2, 2], 18, delta=1); s.assertAlmostEqual(c['v'][3, 2, 2], -18, delta=1)
        s.assertEqual(c['f'][4].min(), 1); s.assertEqual(c['f'][3].max(), 0)


if __name__ == '__main__': unittest.main()
