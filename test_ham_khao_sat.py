# -*- coding: utf-8 -*-
"""Bộ kiểm thử hồi quy cho ham_khao_sat.py.   Chạy:  python -m unittest -v test_ham_khao_sat   (hoặc  python test_ham_khao_sat.py)"""
import contextlib
import importlib.util
import io
import os
import sys
import threading
import unittest
from fractions import Fraction

_DUONG_DAN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ham_khao_sat.py")
_spec = importlib.util.spec_from_file_location("ham_khao_sat", _DUONG_DAN)
hks = importlib.util.module_from_spec(_spec)
sys.modules["ham_khao_sat"] = hks
_spec.loader.exec_module(hks)
hks.CFG.mau = False
hks.CFG.rong_man_hinh = 110


def luoi(a, b, h):
    return [d.x for d in hks.Mien(a, b, h).sinh()]


def phien(pt, start, end, step="1"):
    ph = hks.PhienLamViec()
    ph.start, ph.end, ph.step = start, end, step
    ph.pt_tuy_y = pt
    with contextlib.redirect_stdout(io.StringIO()):
        assert ph.tinh(in_tieu_de=False)
    return ph


def chup(fn, *a):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf), hks.boc_stdout():      # như khi chạy thật: mọi dòng dài được bọc theo cửa sổ
        fn(*a)
    return buf.getvalue()


class TestLuoi(unittest.TestCase):
    def test_giam_bat_dau_tai_start(self):
        self.assertEqual([float(x) for x in luoi("1", "0", "0.3")], [1.0, 0.7, 0.4, 0.1])
        self.assertEqual(luoi("5", "0", "2"), [5, 3, 1])
        self.assertEqual(luoi("3", "0", "2"), [3, 1])

    def test_tang_va_chia_het(self):
        self.assertEqual(luoi("0", "1", "0.25"), [0, Fraction(1, 4), Fraction(1, 2), Fraction(3, 4), 1])
        self.assertEqual(luoi("5", "1", "2"), [5, 3, 1])

    def test_vo_cuc(self):
        d = hks.Mien("-inf", "inf", "1").sinh()
        self.assertEqual(d[0].x, float("-inf"))
        self.assertEqual(d[-1].x, float("inf"))

    def test_loi_nhap(self):
        with self.assertRaises(hks.LoiMien):
            hks.Mien("0", "5", "0")
        with self.assertRaises(hks.LoiMien):
            hks.Mien("inf", "inf", "1")


class TestNguyenTo(unittest.TestCase):
    def test_nho(self):
        self.assertEqual([n for n in range(2, 30) if hks.la_nguyen_to(n)], [2, 3, 5, 7, 11, 13, 17, 19, 23, 29])

    def test_ba_trang_thai(self):
        self.assertIs(hks.la_nguyen_to(2 ** 127 - 1), True)
        self.assertIs(hks.la_nguyen_to(2 ** 127 + 1), False)

    def test_isprime_khong_ep_none_thanh_0(self):
        cu = hks.sy
        hks.sy = None                              # mô phỏng thiếu sympy
        try:
            n = 2 ** 5000 + 1
            self.assertIsNone(hks.la_nguyen_to(n))
            with self.assertRaises(ValueError):
                hks.isprime(n)
            with self.assertRaises(ValueError):    # không được lặp vô hạn
                hks.nextprime(n)
            with self.assertRaises(ValueError):
                hks.prevprime(n)
        finally:
            hks.sy = cu

    def test_nextprime_prevprime(self):
        self.assertEqual(hks.nextprime(100), 101)
        self.assertEqual(hks.prevprime(100), 97)
        self.assertGreater(hks.nextprime(2 ** 1000), 2 ** 1000)


class TestTiemCan(unittest.TestCase):
    def _dong_dung(self, pt, a, b):
        ph = phien(pt, a, b)
        return [l for l in chup(hks.lenh_tiemcan, ph.ds).splitlines() if l.strip().startswith("tiệm cận đứng:")]

    def test_diem_ky_di_ngoai_luoi(self):
        d = self._dong_dung("1/(x-0.123)", "-5", "5")
        self.assertEqual(len(d), 1)
        self.assertIn("123/1000", d[0])

    def test_tan(self):
        d = self._dong_dung("tan(x)", "-5", "5")
        self.assertEqual(len(d), 4)           # ±π/2, ±3π/2

    def test_khong_bao_gia(self):
        self.assertEqual(self._dong_dung("x^2+1", "-5", "5"), [])


class TestNhan(unittest.TestCase):
    def test_khong_goi_doan_hang(self):
        ph = phien("-(x-1/2)^2", "-1", "2")
        out = chup(hks.lenh_cuctri, ph.ds)
        self.assertNotIn("đoạn bằng nhau", out)
        self.assertIn("KHÔNG phải đoạn hằng", " ".join(out.split()))      # dòng dài có thể bị bọc

    def test_hang_that_su(self):
        ph = phien("max(0, min(1, x))*0 + (x if x < 0 else 0) - (x if x < 0 else 0)", "-1", "2")
        out = chup(hks.lenh_cuctri, ph.ds)
        self.assertNotIn("đoạn bằng nhau", out)


class TestBaoMat(unittest.TestCase):
    NGUY_HIEM = ["().__class__", "[x for x in range(10**9)]", "'{0.__class__}'.format(1)", "__import__('os')",
                 "sin.__globals__", "operator.attrgetter('__globals__')(sin)", "math.sin(x)", "np.sum(x)",
                 "x[0]", "{1: 2}", "getattr(x, 'real')", "sum(range(10**9))", "mp.mpf(1)"]

    def test_chan(self):
        for e in self.NGUY_HIEM:
            with self.subTest(e=e):
                with self.assertRaises(hks.LoiBieuThuc):
                    hks.BieuThuc(e)

    def test_toan_binh_thuong_van_chay(self):
        self.assertEqual(hks.BieuThuc("x**2 - 4x + 3").tinh(2), -1)
        self.assertEqual(hks.BieuThuc("sigma(lambda k: 1/k**2, 1, x)").tinh(2), Fraction(5, 4))
        self.assertAlmostEqual(float(hks.BieuThuc("tich_phan(lambda t: exp(-t*t), 0, x)").tinh(1)), 0.7468241328124271, places=10)

    def test_so_khong_lo_khong_treo(self):
        done = {}

        def chay():
            done["a"] = hks.BieuThuc("(1/3)**100000000").tinh(1)
            done["b"] = hks.BieuThuc("10**10**10").tinh(1)
        t = threading.Thread(target=chay, daemon=True)
        t.start()
        t.join(10)
        self.assertFalse(t.is_alive(), "phép lũy thừa khổng lồ bị treo")

    def test_tat_an_toan_phai_co_chu_dich(self):
        hks.CFG.an_toan = False
        try:
            self.assertAlmostEqual(float(hks.BieuThuc("math.sin(x)").tinh(1)), 0.8414709848078965)
        finally:
            hks.CFG.an_toan = True


class TestGiaoDien(unittest.TestCase):
    def test_cat_theo_do_rong(self):
        s = "中文" * 22
        r = hks.cat_ngan(s, 20)
        self.assertLessEqual(hks.do_rong_hien_thi(r), 20)
        self.assertTrue(r.endswith("…"))

    def test_bang_khong_tran_cot(self):
        ph = phien("x + i*x**2 + 1/x", "-3", "3")
        for W in (20, 40, 60, 80, 160):
            with self.subTest(W=W):
                hks.CFG.rong_man_hinh = W
                hks.MAN_HINH.lam_moi()
                out = chup(hks.in_bang, ph.ds.rows)
                dai = max(hks.do_rong_hien_thi(l) for l in out.splitlines())
                self.assertLessEqual(dai, max(W, 20), out)
        hks.CFG.rong_man_hinh = 110
        hks.MAN_HINH.lam_moi()


class TestChucNang(unittest.TestCase):
    def test_cuc_tri_bac2(self):
        out = chup(hks.lenh_cuctri, phien("x^2 - 4x + 3", "-5", "5").ds)
        self.assertIn("CỰC TIỂU", out)

    def test_bpt_tap_nghiem(self):
        out = chup(hks.lenh_bpt, phien("x^2 - 4x + 3 > 0", "-5", "5").ds)
        self.assertIn("(-∞; 1) ∪ (3; +∞)", out)

    def test_bang_bien_thien(self):
        out = chup(hks.lenh_bang_bien_thien, phien("x^3 - 3x", "-inf", "inf").ds)
        self.assertIn("↗", out)
        self.assertIn("↘", out)

    def test_phan_loai(self):
        k = hks.KetQua.tu_gia_tri(1, Fraction(1, 3), hks.NgCanh("py", "tu_dong"))
        self.assertEqual(k.kind, "frac")
        k = hks.KetQua.tu_gia_tri(1, 1 + 2j, hks.NgCanh("py", "tu_dong"))
        self.assertEqual(k.ten_kieu(), "phức Gauss")
        k = hks.KetQua.tu_gia_tri(1, 29, hks.NgCanh("py", "tu_dong"))
        self.assertIn("nguyen_to", hks.tao_nhan(k))

    def test_loc(self):
        ph = phien("x", "1", "30")
        n = len(hks.BoLoc("prime").loc(ph.ds.rows))
        self.assertEqual(n, 10)

    def test_62_phuong_trinh_mau(self):
        for ten, pt in hks.REGISTRY.items():
            if ten in ("fibonacci", "tong_chuoi", "gamma", "giai_thua", "x_mu_x", "mu2", "gioi_han", "tich_phan", "dao_ham"):
                continue                              # nặng khi x rất lớn; đã kiểm tra riêng
            with self.subTest(pt=ten):
                ds = hks.chay(hks.BieuThuc(pt.nguon()), hks.Mien("-3", "3", "1"))
                self.assertGreater(len(ds.rows), 0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
