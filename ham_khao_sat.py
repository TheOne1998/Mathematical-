#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
==============================================================================
  KHẢO SÁT HÀM / PHƯƠNG TRÌNH TRÊN LƯỚI GIÁ TRỊ   —   ham_khao_sat.py
==============================================================================

  Nhập  start, end, step  (hỗ trợ -∞ và +∞)  ->  tính phương trình viết sẵn
  trong code  ->  danh sách kết quả có PHÂN LOẠI KIỂU SỐ đầy đủ (nguyên, phân
  số, vô tỉ, phức, thuần ảo, Gauss, nguyên tố, chính phương, ±∞, NaN, ERR ...)
  và cột tồn tại ∃ / ∄  ->  LỌC theo mọi kiểu số  ->  min / max / cực trị /
  nghiệm / giới hạn / tiệm cận.

  CÁCH DÙNG NHANH
  ---------------
    python ham_khao_sat.py                      # chế độ tương tác (gõ  help)
    python ham_khao_sat.py --pt "x**2-4" --start -5 --end 5 --step 0.5
    python ham_khao_sat.py --pt "sqrt(x)" --start -inf --end inf --step 1 \
                           --loc "phuc" --lenh "ds all" "kieu" "cuctri"

  PHƯƠNG TRÌNH VIẾT Ở ĐÂU?
  ------------------------
  Kéo xuống khu vực  "KHU VỰC NHẬP PHƯƠNG TRÌNH"  (có dấu ████ rất rõ).
  Ở đó dùng  dang_ky_bieu_thuc("ten", "biểu thức theo x", "mô tả")
  hoặc viết hàm Python bình thường với  @dang_ky("ten").
  Rồi đổi  PHUONG_TRINH_HIEN_TAI = "ten"  để chọn phương trình mặc định.

  THƯ VIỆN: math, cmath, fractions, decimal, statistics, itertools, numpy,
  scipy (special/optimize/integrate), mpmath, sympy ... thư viện nào thiếu thì
  chương trình tự giảm tính năng chứ không dừng.
==============================================================================
"""
from __future__ import annotations

import argparse
import ast
import bisect
import cmath
import collections
import contextlib
import csv
import dataclasses
import decimal
import difflib
import fractions
import functools
import heapq
import io
import itertools
import json
import math
import operator
import os
import random
import re
import shlex
import statistics
import sys
import textwrap
import threading
import time
import tokenize
import traceback
import warnings
from decimal import Decimal
from fractions import Fraction

# ---------------------------------------------------------------------------
#  Thư viện tùy chọn (thiếu cũng không sao)
# ---------------------------------------------------------------------------
try:
    import numpy as np
except Exception:  # noqa
    np = None
try:
    import scipy.special as sp_special
except Exception:  # noqa
    sp_special = None
try:
    import scipy.optimize as sp_opt
except Exception:  # noqa
    sp_opt = None
try:
    import scipy.integrate as sp_int
except Exception:  # noqa
    sp_int = None
try:
    import mpmath as mp
except Exception:  # noqa
    mp = None
try:
    import sympy as sy
except Exception:  # noqa
    sy = None

PHIEN_BAN = "2.0"
INF = float("inf")
NAN = float("nan")


# ===========================================================================
#  1. CẤU HÌNH TOÀN CỤC
# ===========================================================================
@dataclasses.dataclass
class CauHinh:
    """Mọi tùy chọn. Đổi ở đây hoặc dùng lệnh  cauhinh  khi đang chạy."""

    # --- Miền nhập mặc định (bấm Enter để dùng) ---
    start_mac_dinh: str = "-inf"
    end_mac_dinh: str = "inf"
    step_mac_dinh: str = "1"

    # --- Cách tính ---
    backend: str = "py"            # py (float/int/phân số) | mp (mpmath chính xác cao) | sym (sympy chính xác tuyệt đối)
    che_do: str = "tu_dong"        # thuc (chỉ số thực) | tu_dong (thực, lỗi miền thì sang phức) | phuc (luôn phức)
    dps: int = 50                  # số chữ số thập phân cho backend mp / sym
    dung_sai: float = 1e-12        # sai số coi là "bằng" khi phân loại số thực dấu phẩy động
    max_mau: int = 10000           # mẫu số lớn nhất khi nhận diện phân số từ số thập phân
    log_mac_dinh: str = "e"        # log(x) một tham số: "e" (ln) hay "10" (lg)
    chia_chinh_xac: bool = True    # int/int -> phân số chính xác (4/2 -> 2 ; 1/3 -> Fraction(1,3))
    hang_thap_phan_chinh_xac: bool = True   # 0.1 trong biểu thức -> đúng 1/10
    x_dang_phan_so: bool = True    # x không nguyên đưa vào hàm dưới dạng Fraction (chính xác)
    can_bac_le_thuc: bool = True   # chế độ thuc: (-8)**(1/3) = -2 (mẫu số lẻ)

    # --- Miền vô cực ---
    cua_so_vo_cuc: str = "20"      # nửa độ rộng lưới thay cho ∞ (vd -∞..∞ -> [-20,20])
    diem_tiem_can: bool = True     # thêm các điểm ±10^k để thấy xu hướng tiệm cận
    muc_tiem_can: tuple = (2, 3, 4, 6, 9, 12)
    so_diem_toi_da: int = 2_000_000

    # --- Hiển thị ---
    so_chu_so: int = 12            # số chữ số có nghĩa khi in số thực
    mau: bool = True               # tô màu ANSI
    kich_thuoc_trang: int = 40     # số dòng mỗi trang
    cot_dac_diem: bool = True      # in thêm cột "đặc điểm" (nguyên tố, chính phương, ...)
    tu_chay: bool = True           # tự tính lại khi đổi miền / phương trình / cấu hình

    # --- Phân tích ---
    thoi_gian_sympy: float = 20.0  # giây tối đa cho mỗi phép toán sympy
    so_cuc_tri_toi_da: int = 60


CFG = CauHinh()


# ===========================================================================
#  2. REGISTRY PHƯƠNG TRÌNH  (khu vực người dùng nằm ngay bên dưới)
# ===========================================================================
class PhuongTrinh:
    """Một phương trình đã đăng ký: biểu thức (chuỗi) hoặc hàm Python."""

    def __init__(self, ten, bieu_thuc=None, ham=None, mo_ta=""):
        self.ten = ten
        self.bieu_thuc = bieu_thuc
        self.ham = ham
        self.mo_ta = mo_ta

    def nguon(self):
        return self.bieu_thuc if self.bieu_thuc is not None else self.ham

    def hien_thi(self):
        if self.bieu_thuc is not None:
            return self.bieu_thuc
        return "<hàm Python %s>" % getattr(self.ham, "__name__", "?")


REGISTRY: "collections.OrderedDict[str, PhuongTrinh]" = collections.OrderedDict()


def dang_ky_bieu_thuc(ten, bieu_thuc, mo_ta=""):
    """Đăng ký phương trình dạng chuỗi theo biến x."""
    REGISTRY[ten] = PhuongTrinh(ten, bieu_thuc=bieu_thuc, mo_ta=mo_ta)


def dang_ky(ten, mo_ta=""):
    """Decorator: đăng ký hàm Python  f(x) -> giá trị | [nhiều giá trị]."""
    def boc(fn):
        REGISTRY[ten] = PhuongTrinh(ten, ham=fn, mo_ta=mo_ta or (fn.__doc__ or "").strip())
        return fn
    return boc


# ██████████████████████████████████████████████████████████████████████████████
# ██                                                                          ██
# ██               KHU VỰC NHẬP PHƯƠNG TRÌNH  (SỬA Ở ĐÂY)                      ██
# ██                                                                          ██
# ██  - Biến là  x  (cũng chấp nhận t / z / n nếu biểu thức chỉ có 1 biến).   ██
# ██  - Viết toán học tự nhiên:  2x, 2(x+1), x^2, √x, |x|, n!, π, ∞, ln, lg    ██
# ██  - Dạng phương trình  "VẾ_TRÁI = VẾ_PHẢI"  -> khảo sát  F = VT - VP      ██
# ██  - Hàm nhiều giá trị: pm(a) = (+a, -a) ; hoặc trả về list/tuple.         ██
# ██  - Gõ  help ham  khi chạy để xem toàn bộ hàm / hằng số có sẵn.            ██
# ██                                                                          ██
# ██████████████████████████████████████████████████████████████████████████████
PHUONG_TRINH_HIEN_TAI = "bac2"          # <<< chọn phương trình mặc định ở đây

# ---- Đa thức / hữu tỷ ------------------------------------------------------
dang_ky_bieu_thuc("tuyen_tinh", "2x + 1", "Hàm bậc nhất")
dang_ky_bieu_thuc("bac2", "x**2 - 4x + 3", "Parabol, nghiệm 1 và 3, cực tiểu tại x=2")
dang_ky_bieu_thuc("bac3", "x^3 - 3x", "Hàm bậc ba: cực đại x=-1, cực tiểu x=1")
dang_ky_bieu_thuc("bac4", "x^4 - 5x^2 + 4", "Trùng phương: 3 cực trị")
dang_ky_bieu_thuc("huu_ti", "(x**2 - 1)/(x - 1)", "Lỗ thủng tại x=1 (ERR chia 0)")
dang_ky_bieu_thuc("nghich_dao", "1/x", "Hyperbol, tiệm cận đứng x=0, ngang y=0")
dang_ky_bieu_thuc("huu_ti2", "(x^2 + 1)/(x - 2)", "Tiệm cận đứng và xiên")
dang_ky_bieu_thuc("phuong_trinh", "x**2 = 2x + 3", "Dạng 'VT = VP' -> F = x²-2x-3, nghiệm -1 và 3")
dang_ky_bieu_thuc("pt_phuc", "x**2 + 1", "Không có nghiệm thực, nghiệm phức ±i")
dang_ky_bieu_thuc("pt_phuc2", "x**2 + x + 1", "Nghiệm phức: (-1 ± i√3)/2")
dang_ky_bieu_thuc("bac5", "x**5 - x + 1", "Bậc 5: 1 nghiệm thực + 4 nghiệm phức")

# ---- Căn, mũ, logarit -----------------------------------------------------
dang_ky_bieu_thuc("can2", "√x", "Căn bậc 2; x<0 cho kết quả phức (chế độ tu_dong)")
dang_ky_bieu_thuc("can3", "cbrt(x)", "Căn bậc 3 thực (có cả số âm)")
dang_ky_bieu_thuc("can_nx", "x^(1/3)", "Lũy thừa 1/3; ở chế độ 'thuc' x<0 cho căn thực")
dang_ky_bieu_thuc("ln", "ln(x)", "Logarit tự nhiên; x<0 cho số phức, x=0 lỗi")
dang_ky_bieu_thuc("lg", "lg(x)", "Logarit thập phân")
dang_ky_bieu_thuc("log_co_so", "log(x, 2)", "Logarit cơ số 2")
dang_ky_bieu_thuc("mu2", "2^x", "Hàm mũ cơ số 2 (số nguyên chính xác)")
dang_ky_bieu_thuc("exp_gauss", "exp(-x^2)", "Hình chuông Gauss")
dang_ky_bieu_thuc("can_phuc", "sqrt(x**2 - 4)", "Căn có biệt thức âm -> thuần ảo")
dang_ky_bieu_thuc("log_abs", "ln(|x|)", "ln|x|, lỗi duy nhất tại x=0")
dang_ky_bieu_thuc("x_mu_x", "x^x", "x^x: nguyên, phân số, phức ... đủ cả")

# ---- Lượng giác ------------------------------------------------------------
dang_ky_bieu_thuc("sin", "sin(x)", "Sin; cực trị tại π/2 + kπ")
dang_ky_bieu_thuc("tan", "tan(x)", "Tan; tiệm cận đứng tại π/2 + kπ")
dang_ky_bieu_thuc("sinc", "sin(x)/x", "sinc, lỗi tại x=0, giới hạn 1")
dang_ky_bieu_thuc("sin_xx", "x*sin(1/x)", "Dao động mạnh gần 0")
dang_ky_bieu_thuc("asin", "asin(x)", "arcsin: |x|>1 cho số phức")
dang_ky_bieu_thuc("acosh", "acosh(x)", "arcosh: x<1 cho số phức")

# ---- Phức ------------------------------------------------------------------
dang_ky_bieu_thuc("exp_i", "exp(i*x)", "Vòng tròn đơn vị: e^{ix}")
dang_ky_bieu_thuc("phuc_hon_hop", "x + i*x**2", "Số phức Gauss với x nguyên")
dang_ky_bieu_thuc("euler", "exp(i*pi*x) + 1", "Đồng nhất thức Euler: =0 khi x lẻ")
dang_ky_bieu_thuc("can_i", "(-1)^(x/2)", "Lũy thừa phức của -1")

# ---- Đặc biệt / số học -----------------------------------------------------
dang_ky_bieu_thuc("gamma", "gamma(x)", "Hàm Gamma, cực điểm tại 0,-1,-2,...")
dang_ky_bieu_thuc("giai_thua", "x!", "Giai thừa chính xác (số nguyên lớn)")
dang_ky_bieu_thuc("zeta", "zeta(x)", "Zeta Riemann, cực điểm x=1")
dang_ky_bieu_thuc("fibonacci", "fib(x)", "Dãy Fibonacci")
dang_ky_bieu_thuc("bessel", "besselj(0, x)", "Bessel loại 1 bậc 0")
dang_ky_bieu_thuc("lambert", "lambertw(x)", "Lambert W (phức khi x < -1/e)")
dang_ky_bieu_thuc("erf", "erf(x)", "Hàm sai số")
dang_ky_bieu_thuc("phan_nguyen", "floor(x) + frac(x)", "Phần nguyên + phần lẻ = x")
dang_ky_bieu_thuc("euler_phi", "totient(x)", "Hàm phi Euler (x nguyên dương)")
dang_ky_bieu_thuc("la_nguyen_to", "isprime(x)", "1 nếu x nguyên tố, ngược lại 0")
dang_ky_bieu_thuc("tuyet_doi", "|x - 2| + |x + 1|", "Cực tiểu trên cả đoạn [-1, 2]")
dang_ky_bieu_thuc("tung_khuc", "x**2 if x < 0 else (1 if x == 0 else sqrt(x))", "Hàm tùy khúc")
dang_ky_bieu_thuc("hai_nhanh", "pm(sqrt(x))", "Hàm đa trị: ±√x (mỗi x ra 2 dòng)")
dang_ky_bieu_thuc("tong_chuoi", "sigma(lambda k: 1/k**2, 1, x)", "Tổng 1/k² (x nguyên ≥ 1) -> π²/6")
dang_ky_bieu_thuc("tich_phan", "tich_phan(lambda t: exp(-t*t), 0, x)", "∫0..x e^{-t²} dt")
dang_ky_bieu_thuc("dao_ham", "dao_ham(lambda t: t*sin(t), x)", "Đạo hàm số của t·sin t")
dang_ky_bieu_thuc("gioi_han", "gioi_han(lambda t: sin(t)/t, x)", "Giới hạn số khi t -> x")
dang_ky_bieu_thuc("tuan_hoan", "sin(x) + cos(sqrt(2)*x)", "Tổng hai dao động không đồng chu kỳ")


@dang_ky("python_tuy_y", "Ví dụ hàm Python thuần: tùy khúc có điều kiện + nhiều nhánh")
def _vi_du_python(x):
    """Trả về list nếu muốn nhiều giá trị cho mỗi x."""
    if x == 0:
        return 0
    if x < 0:
        return [math.log(-x), -math.log(-x)]
    return math.sin(x) / x


# ██████████████████████████████████████████████████████████████████████████████
# ██                       HẾT KHU VỰC NHẬP PHƯƠNG TRÌNH                      ██
# ██████████████████████████████████████████████████████████████████████████████


# ===========================================================================
#  3. TIỆN ÍCH GIAO DIỆN (màu, định dạng số, khung)
# ===========================================================================
def _co_mau():
    return CFG.mau and sys.stdout.isatty() and not os.environ.get("NO_COLOR")


def _to(ma, s):
    return "\033[%sm%s\033[0m" % (ma, s) if _co_mau() else s


def dam(s): return _to("1", s)
def xam(s): return _to("90", s)
def do_(s): return _to("31", s)
def xanh_la(s): return _to("32", s)
def vang(s): return _to("33", s)
def xanh_duong(s): return _to("34", s)
def tim(s): return _to("35", s)
def lam(s): return _to("36", s)


def in_loi(s):
    print(do_("✗ " + s))


def in_ok(s):
    print(xanh_la("✓ " + s))


def in_canh_bao(s):
    print(vang("! " + s))


def do_rong_hien_thi(s):
    """Độ rộng hiển thị gần đúng (bỏ mã màu, ký tự rộng tính 2)."""
    s = re.sub(r"\x1b\[[0-9;]*m", "", s)
    w = 0
    for ch in s:
        if unicodedata_combining(ch):
            continue
        w += 2 if _la_rong(ch) else 1
    return w


def unicodedata_combining(ch):
    import unicodedata
    return unicodedata.combining(ch) != 0


def _la_rong(ch):
    import unicodedata
    return unicodedata.east_asian_width(ch) in ("W", "F")


def can_le(s, w, trai=True):
    d = do_rong_hien_thi(s)
    if d >= w:
        return s
    pad = " " * (w - d)
    return s + pad if trai else pad + s


def cat_ngan(s, w):
    """Cắt chuỗi (không mã màu) dài quá w ký tự -> thêm …"""
    return s if len(s) <= w else s[: max(1, w - 1)] + "…"


def dinh_dang_so_lon(n, toi_da=40):
    """In số nguyên lớn gọn: 1234…e+57 (58 chữ số)."""
    s = str(abs(n))
    dau = "-" if n < 0 else ""
    if len(s) <= toi_da:
        return dau + s
    return "%s%s.%se+%d (%d chữ số)" % (dau, s[0], s[1:12], len(s) - 1, len(s))


def dinh_dang_float(v, n=None):
    n = n or CFG.so_chu_so
    if v != v:
        return "NaN"
    if v == INF:
        return "+∞"
    if v == -INF:
        return "-∞"
    if v == 0:
        return "0"
    s = format(v, ".%dg" % n)
    if "e" in s:
        m, e = s.split("e")
        s = "%se%+d" % (m, int(e))
    return s


def dinh_dang_x(v):
    """In giá trị x (int / Fraction / float) gọn, thập phân nếu mẫu chỉ có 2 và 5."""
    if isinstance(v, bool):
        return str(int(v))
    if isinstance(v, int):
        return dinh_dang_so_lon(v, 30)
    if isinstance(v, Fraction):
        if v.denominator == 1:
            return dinh_dang_so_lon(v.numerator, 30)
        d = v.denominator
        while d % 2 == 0:
            d //= 2
        while d % 5 == 0:
            d //= 5
        if d == 1:
            with decimal.localcontext() as c:
                c.prec = 80
                return format((Decimal(v.numerator) / Decimal(v.denominator)).normalize(), "f")
        return "%d/%d" % (v.numerator, v.denominator)
    if isinstance(v, float):
        if v == INF:
            return "+∞"
        if v == -INF:
            return "-∞"
        return dinh_dang_float(v, 15)
    return str(v)


# ===========================================================================
#  4. SỐ HỌC: nguyên tố, chính phương, Fibonacci, phân tích thừa số ...
# ===========================================================================
_NGUYEN_TO_NHO = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
_SO_HOAN_HAO = (6, 28, 496, 8128, 33550336, 8589869056, 137438691328,
                2305843008139952128, 2658455991569831744654692615953842176)
_GIOI_HAN_BIT = 4096     # số nguyên lớn hơn thế này thì bỏ qua các phép thử số học nặng


def la_nguyen_to(n):
    """Kiểm tra nguyên tố (Miller–Rabin tất định tới 3.3e24; lớn hơn dùng sympy nếu có)."""
    if n < 2:
        return False
    for p in _NGUYEN_TO_NHO:
        if n == p:
            return True
        if n % p == 0:
            return False
    if n < 1681:       # 41**2
        return True
    if n.bit_length() > _GIOI_HAN_BIT:
        return None
    if n >= 3317044064679887385961981:
        if sy is not None:
            try:
                return bool(sy.isprime(n))
            except Exception:
                pass
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    co_so = _NGUYEN_TO_NHO if n < 3317044064679887385961981 else _NGUYEN_TO_NHO + (43, 47, 53, 59, 61, 67, 71)
    for a in co_so:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def la_chinh_phuong(n):
    if n < 0:
        return False
    r = math.isqrt(n)
    return r * r == n


def can_lap_phuong_nguyen(n):
    """Căn bậc 3 nguyên (làm tròn xuống) của n >= 0."""
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 2) // 3)
    while True:
        y = (2 * x + n // (x * x)) // 3
        if y >= x:
            break
        x = y
    while x ** 3 > n:
        x -= 1
    while (x + 1) ** 3 <= n:
        x += 1
    return x


def la_lap_phuong(n):
    r = can_lap_phuong_nguyen(abs(n))
    return r ** 3 == abs(n)


def la_fibonacci(n):
    if n < 0:
        return False
    return la_chinh_phuong(5 * n * n + 4) or la_chinh_phuong(5 * n * n - 4)


def la_tam_giac(n):
    return n >= 0 and la_chinh_phuong(8 * n + 1)


def la_giai_thua(n):
    if n < 1:
        return False
    f, k = 1, 1
    while f < n:
        k += 1
        f *= k
    return f == n


def la_luy_thua_2(n):
    return n > 0 and (n & (n - 1)) == 0


def phan_tich_thua_so(n):
    """Trả về dict {nguyên_tố: số_mũ} hoặc None nếu quá lớn."""
    n = abs(int(n))
    if n < 2:
        return {}
    if n.bit_length() > 200 and sy is None:
        return None
    res = collections.Counter()
    for p in (2, 3, 5):
        while n % p == 0:
            res[p] += 1
            n //= p
    p, buoc = 7, (4, 2, 4, 2, 4, 6, 2, 6)
    i = 0
    while p * p <= n and p < 200000:
        while n % p == 0:
            res[p] += 1
            n //= p
        p += buoc[i % 8]
        i += 1
    if n > 1:
        if n < 200000 ** 2 or la_nguyen_to(n):
            res[n] += 1
        elif sy is not None:
            try:
                for q, e in sy.factorint(n).items():
                    res[int(q)] += int(e)
            except Exception:
                return None
        else:
            return None
    return dict(res)


def la_hoan_hao(n):
    return n in _SO_HOAN_HAO


def fib(n):
    """Fibonacci F(n), nhân đôi nhanh; hỗ trợ n âm (F(-n) = (-1)^(n+1) F(n))."""
    n = _ep_nguyen(n, "fib")
    if abs(n) > 200000:
        if mp is not None:
            with mp.workdps(30):
                return mp.fib(n)
        raise OverflowError("fib: chỉ số quá lớn")

    def nhanh(k):
        if k == 0:
            return (0, 1)
        a, b = nhanh(k >> 1)
        c = a * (2 * b - a)
        d = a * a + b * b
        return (d, c + d) if k & 1 else (c, d)
    if n < 0:
        v = nhanh(-n)[0]
        return v if (-n) % 2 == 1 else -v
    return nhanh(n)[0]


def lucas(n):
    n = _ep_nguyen(n, "lucas")
    if abs(n) > 200000:
        raise OverflowError("lucas: chỉ số quá lớn")
    if n >= 0:
        return 2 * fib(n + 1) - fib(n)
    m = -n
    v = lucas(m)
    return v if m % 2 == 0 else -v


def _ep_nguyen(v, ten="hàm"):
    """Ép về int nếu v nguyên (kể cả float 3.0, Fraction 6/2, mpf); ngược lại ValueError."""
    if isinstance(v, bool):
        return int(v)
    if isinstance(v, int):
        return v
    if isinstance(v, Fraction):
        if v.denominator == 1:
            return v.numerator
        raise ValueError("%s: đối số phải là số nguyên" % ten)
    if isinstance(v, float):
        if v.is_integer():
            return int(v)
        raise ValueError("%s: đối số phải là số nguyên" % ten)
    if isinstance(v, complex):
        if v.imag == 0 and v.real.is_integer():
            return int(v.real)
        raise ValueError("%s: đối số phải là số nguyên" % ten)
    if mp is not None and isinstance(v, (mp.mpf, mp.mpc)):
        if isinstance(v, mp.mpc):
            if v.imag != 0:
                raise ValueError("%s: đối số phải là số nguyên" % ten)
            v = v.real
        if v == int(v):
            return int(v)
        raise ValueError("%s: đối số phải là số nguyên" % ten)
    if sy is not None and isinstance(v, sy.Basic):
        if v.is_integer:
            return int(v)
        raise ValueError("%s: đối số phải là số nguyên" % ten)
    try:
        return _ep_nguyen(float(v), ten)
    except (TypeError, ValueError):
        raise ValueError("%s: đối số phải là số nguyên" % ten)


def isprime(n):
    n = _ep_nguyen(n, "isprime")
    r = la_nguyen_to(n)
    return 1 if r else 0


def nextprime(n):
    n = _ep_nguyen(n, "nextprime") + 1
    while not la_nguyen_to(n):
        n += 1
    return n


def prevprime(n):
    n = _ep_nguyen(n, "prevprime") - 1
    if n < 2:
        raise ValueError("không có số nguyên tố nhỏ hơn 2")
    while not la_nguyen_to(n):
        n -= 1
    return n


def totient(n):
    n = _ep_nguyen(n, "totient")
    if n < 1:
        raise ValueError("totient: cần số nguyên dương")
    pt = phan_tich_thua_so(n)
    if pt is None:
        raise ValueError("totient: số quá lớn để phân tích")
    kq = n
    for p in pt:
        kq = kq // p * (p - 1)
    return kq


def so_uoc(n):
    n = _ep_nguyen(n, "so_uoc")
    if n < 1:
        raise ValueError("so_uoc: cần số nguyên dương")
    pt = phan_tich_thua_so(n)
    if pt is None:
        raise ValueError("so_uoc: số quá lớn")
    kq = 1
    for e in pt.values():
        kq *= e + 1
    return kq


def tong_uoc(n):
    n = _ep_nguyen(n, "tong_uoc")
    if n < 1:
        raise ValueError("tong_uoc: cần số nguyên dương")
    pt = phan_tich_thua_so(n)
    if pt is None:
        raise ValueError("tong_uoc: số quá lớn")
    kq = 1
    for p, e in pt.items():
        kq *= (p ** (e + 1) - 1) // (p - 1)
    return kq


def mobius(n):
    n = _ep_nguyen(n, "mobius")
    if n < 1:
        raise ValueError("mobius: cần số nguyên dương")
    pt = phan_tich_thua_so(n)
    if pt is None:
        raise ValueError("mobius: số quá lớn")
    if any(e > 1 for e in pt.values()):
        return 0
    return -1 if len(pt) % 2 else 1


def tong_chu_so(n, co_so=10):
    n = abs(_ep_nguyen(n, "tong_chu_so"))
    s = 0
    while n:
        n, r = divmod(n, co_so)
        s += r
    return s


def dao_so(n):
    n = _ep_nguyen(n, "dao_so")
    return int(str(abs(n))[::-1]) * (1 if n >= 0 else -1)


def so_phan_hoach(n):
    """p(n): số cách phân hoạch (đệ quy Euler, bộ nhớ đệm)."""
    n = _ep_nguyen(n, "phan_hoach")
    if n < 0:
        return 0
    if n > 20000:
        raise OverflowError("phan_hoach: n quá lớn")
    p = [1] + [0] * n
    for i in range(1, n + 1):
        k, tong = 1, 0
        while True:
            g1 = k * (3 * k - 1) // 2
            if g1 > i:
                break
            dau = 1 if k % 2 else -1
            tong += dau * p[i - g1]
            g2 = k * (3 * k + 1) // 2
            if g2 <= i:
                tong += dau * p[i - g2]
            k += 1
        p[i] = tong
    return p[n]


# ===========================================================================
#  5. MIỀN GIÁ TRỊ: start / end / step (kể cả -∞, +∞)
# ===========================================================================
class LoiMien(Exception):
    """Lỗi nhập miền."""


_TU_VC_DUONG = {"inf", "+inf", "infinity", "+infinity", "oo", "+oo", "∞", "+∞",
                "vc", "+vc", "vocuc", "+vocuc", "vôcực", "+vôcực"}
_TU_VC_AM = {"-inf", "-infinity", "-oo", "-∞", "-vc", "-vocuc", "-vôcực"}


def doc_gia_tri(txt):
    """
    Đọc một số người dùng nhập. Trả về:
      * Fraction  (chính xác: 3, -2, 0.1, 0,5, 1/3, 1e-3)
      * float     (±inf hoặc biểu thức vô tỉ như pi/2, sqrt(2))
    Hỗ trợ: inf, +inf, -inf, ∞, -∞, oo, vc ...
    """
    if isinstance(txt, bool):
        raise LoiMien("giá trị logic không hợp lệ")
    if isinstance(txt, Fraction):
        return txt
    if isinstance(txt, int):
        return Fraction(txt)
    if isinstance(txt, float):
        if txt != txt:
            raise LoiMien("NaN không hợp lệ")
        if math.isinf(txt):
            return txt
        return Fraction(repr(txt))
    s = str(txt).strip()
    if not s:
        raise LoiMien("giá trị rỗng")
    g = s.replace(" ", "").replace("_", "").lower()
    if g in _TU_VC_DUONG:
        return INF
    if g in _TU_VC_AM:
        return -INF
    if re.fullmatch(r"[+-]?\d+,\d+", g):          # 0,5 kiểu Việt Nam
        g = g.replace(",", ".")
    g = g.replace("−", "-").replace("–", "-")
    try:
        return Fraction(g)
    except (ValueError, ZeroDivisionError):
        pass
    # biểu thức hằng: pi/2, sqrt(2), 2*pi, -e ...
    try:
        bt = BieuThuc(g, ten="hằng", backend="py", che_do="thuc", chi_hang=True)
        v = bt.goi(None)
    except LoiBieuThuc as ex:
        raise LoiMien("không đọc được '%s': %s" % (s, ex))
    except Exception as ex:  # noqa
        raise LoiMien("không đọc được '%s': %s" % (s, ex))
    return _ve_so_thuc_mien(v, s)


def _ve_so_thuc_mien(v, goc=""):
    if isinstance(v, bool):
        v = int(v)
    if isinstance(v, int):
        return Fraction(v)
    if isinstance(v, Fraction):
        return v
    if isinstance(v, complex):
        if v.imag != 0:
            raise LoiMien("'%s' là số phức, miền chỉ nhận số thực" % goc)
        v = v.real
    if mp is not None and isinstance(v, mp.mpf):
        v = float(v)
    if mp is not None and isinstance(v, mp.mpc):
        if v.imag != 0:
            raise LoiMien("'%s' là số phức, miền chỉ nhận số thực" % goc)
        v = float(v.real)
    if sy is not None and isinstance(v, sy.Basic):
        v = float(v)
    if isinstance(v, float):
        if v != v:
            raise LoiMien("'%s' cho NaN" % goc)
        return v
    raise LoiMien("'%s' không phải số thực" % goc)


def _la_vc(v):
    return isinstance(v, float) and math.isinf(v)


@dataclasses.dataclass
class DiemLuoi:
    x: object          # int | Fraction | float
    loai: str          # "lưới" | "biên ∞" | "tiệm cận"


class Mien:
    """
    Miền khảo sát [start, end] với bước step.
      * start/end có thể là ±inf: lưới số học nằm trong "cửa sổ" cua_so_vo_cuc,
        thêm hai điểm biên ±∞ (tính theo giới hạn) và (tùy chọn) các điểm ±10^k
        để quan sát tiệm cận.
      * start > end  -> duyệt giảm dần.
      * Dùng Fraction -> lưới KHÔNG tích lũy sai số dấu phẩy động.
    """

    def __init__(self, start, end, step, cua_so=None):
        self.start = doc_gia_tri(start)
        self.end = doc_gia_tri(end)
        self.step = doc_gia_tri(step)
        self.cua_so = doc_gia_tri(cua_so if cua_so is not None else CFG.cua_so_vo_cuc)
        self._kiem_tra()

    # ----- kiểm tra -------------------------------------------------------
    def _kiem_tra(self):
        s, e, h = self.start, self.end, self.step
        if _la_vc(h) or h == 0 and s != e:
            raise LoiMien("step phải là số hữu hạn khác 0 (trừ khi start = end)")
        if _la_vc(self.cua_so) or self.cua_so <= 0:
            raise LoiMien("cửa sổ vô cực phải là số dương hữu hạn")
        if s == INF and e == INF or s == -INF and e == -INF:
            raise LoiMien("start và end cùng là một vô cực: miền rỗng")
        self.canh_bao = []
        if h != 0 and h < 0:
            self.canh_bao.append("step âm: dùng |step|, hướng duyệt theo start/end")
        if s != e and not (_la_vc(s) or _la_vc(e)) and s < e and h < 0:
            pass

    @property
    def giam(self):
        return self.start > self.end

    @property
    def dang_phan_so(self):
        return all(isinstance(v, Fraction) or _la_vc(v) for v in (self.start, self.end, self.step, self.cua_so))

    # ----- cửa sổ hữu hạn -------------------------------------------------
    def _cua_so_huu_han(self):
        """Trả về (a, b, mốc, vc_trai, vc_phai) với a<=b hữu hạn (không phụ thuộc chiều duyệt)."""
        lo, hi = (self.end, self.start) if self.giam else (self.start, self.end)
        L = self.cua_so
        vc_trai, vc_phai = lo == -INF, hi == INF
        if vc_trai and vc_phai:
            return -L, L, "giua", True, True
        if vc_trai:
            return hi - L, hi, "phai", True, False
        if vc_phai:
            return lo, lo + L, "trai", False, True
        return lo, hi, "trai", False, False

    def _luoi_tang(self):
        a, b, moc, _, _ = self._cua_so_huu_han()
        h = abs(self.step)
        if self.start == self.end:
            return [a]
        if self.dang_phan_so:
            if moc == "giua":
                m = int(self.cua_so // h)
                return [k * h for k in range(-m, m + 1)]
            if moc == "phai":
                n = int((b - a) // h)
                return [b - k * h for k in range(n, -1, -1)]
            n = int((b - a) // h)
            return [a + k * h for k in range(n + 1)]
        # nhánh số thực (có hằng vô tỉ)
        a, b, h = float(a), float(b), float(h)
        eps = 1e-9
        if moc == "giua":
            m = int(math.floor(b / h + eps))
            return [k * h for k in range(-m, m + 1)]
        if moc == "phai":
            n = int(math.floor((b - a) / h + eps))
            return [b - k * h for k in range(n, -1, -1)]
        n = int(math.floor((b - a) / h + eps))
        return [a + k * h for k in range(n + 1)]

    def so_diem_luoi(self):
        """Số điểm lưới hữu hạn (ước lượng nhanh, không sinh danh sách)."""
        if self.start == self.end:
            return 1
        a, b, moc, _, _ = self._cua_so_huu_han()
        h = abs(self.step)
        if moc == "giua":
            return int(2 * (self.cua_so // h)) + 1 if self.dang_phan_so else int(2 * (float(self.cua_so) / float(h))) + 1
        return int((b - a) // h) + 1 if self.dang_phan_so else int((float(b) - float(a)) / float(h) + 1e-9) + 1

    def diem_tiem_can(self):
        """Các điểm ±10^k ngoài cửa sổ, nằm trong miền."""
        if not CFG.diem_tiem_can:
            return []
        a, b, _, vt, vp = self._cua_so_huu_han()
        res = []
        for k in CFG.muc_tiem_can:
            v = Fraction(10) ** k
            if vp and v > b:
                res.append(v)
            if vt and -v < a:
                res.append(-v)
        return sorted(set(res))

    def sinh(self):
        """Sinh danh sách DiemLuoi theo đúng chiều duyệt."""
        n = self.so_diem_luoi()
        if n > CFG.so_diem_toi_da:
            raise LoiMien("lưới có ~%s điểm, vượt giới hạn %s (tăng step, thu hẹp miền hoặc cauhinh so_diem_toi_da)"
                          % (format(n, ","), format(CFG.so_diem_toi_da, ",")))
        a, b, _, vt, vp = self._cua_so_huu_han()
        tang = []
        if vt:
            tang.append(DiemLuoi(-INF, "biên ∞"))
        for v in self.diem_tiem_can():
            if v < a:
                tang.append(DiemLuoi(v, "tiệm cận"))
        for v in self._luoi_tang():
            tang.append(DiemLuoi(_chuan_x(v), "lưới"))
        for v in self.diem_tiem_can():
            if v > b:
                tang.append(DiemLuoi(v, "tiệm cận"))
        if vp:
            tang.append(DiemLuoi(INF, "biên ∞"))
        # chuẩn hóa x của điểm tiệm cận
        for d in tang:
            if isinstance(d.x, Fraction):
                d.x = _chuan_x(d.x)
        if self.giam:
            tang.reverse()
        return tang

    def mo_ta(self):
        def f(v):
            return dinh_dang_x(v)
        s = "start=%s  end=%s  step=%s" % (f(self.start), f(self.end), f(abs(self.step)))
        if _la_vc(self.start) or _la_vc(self.end):
            s += "  (∞ -> cửa sổ ±%s%s)" % (f(self.cua_so), " + điểm tiệm cận" if CFG.diem_tiem_can else "")
        s += "  | ~%s điểm lưới" % format(self.so_diem_luoi(), ",")
        return s


def _chuan_x(v):
    """Fraction nguyên -> int ; Fraction không nguyên -> Fraction hoặc float (theo cấu hình)."""
    if isinstance(v, Fraction):
        if v.denominator == 1:
            return int(v.numerator)
        return v if CFG.x_dang_phan_so else float(v)
    return v


# ===========================================================================
#  6. BIÊN DỊCH BIỂU THỨC  (viết toán học tự nhiên -> hàm Python an toàn)
# ===========================================================================
class LoiBieuThuc(Exception):
    """Lỗi cú pháp / tên chưa định nghĩa trong biểu thức."""


class NgCanh:
    """Ngữ cảnh đánh giá: backend + chế độ số (thực / tự động / phức)."""

    def __init__(self, backend=None, che_do=None):
        self.backend = backend or CFG.backend
        self.che_do = che_do or CFG.che_do
        self.log_mac_dinh = CFG.log_mac_dinh
        if self.backend == "mp" and mp is None:
            raise LoiBieuThuc("backend 'mp' cần thư viện mpmath (pip install mpmath)")
        if self.backend == "sym" and sy is None:
            raise LoiBieuThuc("backend 'sym' cần thư viện sympy (pip install sympy)")
        if self.backend not in ("py", "mp", "sym"):
            raise LoiBieuThuc("backend phải là py | mp | sym")
        if self.che_do not in ("thuc", "tu_dong", "phuc"):
            raise LoiBieuThuc("che_do phải là thuc | tu_dong | phuc")


# ---------------------------------------------------------------------------
#  6.1  Tiền xử lý văn bản
# ---------------------------------------------------------------------------
_THAY_KY_TU = {
    "×": "*", "·": "*", "⋅": "*", "÷": "/", "−": "-", "–": "-", "—": "-",
    "π": "pi", "τ": "tau", "φ": "phi", "∞": "inf",
    "²": "**2", "³": "**3", "⁴": "**4", "⁵": "**5", "⁶": "**6", "⁷": "**7",
    "⁻¹": "**(-1)", "≤": "<=", "≥": ">=", "≠": "!=", "“": '"', "”": '"',
    "’": "'", "‘": "'", "ⅈ": "i",
}
_TU_KHOA_PY = {"if", "else", "for", "in", "and", "or", "not", "is", "lambda", "from"}


def _thay_khung_tuyet_doi(s):
    """|a+b| -> abs(a+b) (không lồng nhau)."""
    if s.count("|") < 2 or s.count("|") % 2:
        return s
    phan = s.split("|")
    out = phan[0]
    for i in range(1, len(phan)):
        out += ("abs(" if i % 2 == 1 else ")") + phan[i]
    return out


def _thay_giai_thua(s):
    """n! , (expr)! -> factorial(...) (không nhầm với !=)."""
    while True:
        m = None
        for mm in re.finditer(r"!(?!=)", s):
            m = mm
            break
        if m is None:
            return s
        i = m.start()
        j = i - 1
        while j >= 0 and s[j] == " ":
            j -= 1
        if j < 0:
            raise LoiBieuThuc("dấu ! đứng đầu biểu thức")
        if s[j] == ")":
            depth, k = 0, j
            while k >= 0:
                if s[k] == ")":
                    depth += 1
                elif s[k] == "(":
                    depth -= 1
                    if depth == 0:
                        break
                k -= 1
            if k < 0:
                raise LoiBieuThuc("ngoặc không khớp trước dấu !")
            # gồm cả tên hàm đứng trước '('
            k2 = k
            while k2 > 0 and (s[k2 - 1].isalnum() or s[k2 - 1] == "_"):
                k2 -= 1
            s = s[:k2] + "factorial(" + s[k2:j + 1] + ")" + s[i + 1:]
        else:
            k = j
            while k >= 0 and (s[k].isalnum() or s[k] in "._"):
                k -= 1
            tok = s[k + 1:j + 1]
            if not tok:
                raise LoiBieuThuc("không tìm thấy toán hạng trước dấu !")
            s = s[:k + 1] + "factorial(" + tok + ")" + s[i + 1:]


def _tach_phuong_trinh(s):
    """Tách 'VT = VP' ở độ sâu ngoặc 0. Trả về (vt, vp) hoặc None."""
    depth = 0
    vt_idx = []
    for i, ch in enumerate(s):
        if ch in "([{":
            depth += 1
        elif ch in ")]}":
            depth -= 1
        elif ch == "=" and depth == 0:
            truoc = s[i - 1] if i > 0 else ""
            sau = s[i + 1] if i + 1 < len(s) else ""
            if truoc in "=<>!:" or sau == "=":
                continue
            vt_idx.append(i)
    if not vt_idx:
        return None
    if len(vt_idx) > 1:
        raise LoiBieuThuc("có nhiều hơn một dấu '=' (chỉ cho phép dạng VT = VP)")
    i = vt_idx[0]
    return s[:i], s[i + 1:]


def _nhan_ngam(s):
    """2x -> 2*x ; 2(x+1) -> 2*(x+1) ; (a)(b) -> (a)*(b) ; 2pi -> 2*pi."""
    try:
        toks = list(tokenize.generate_tokens(io.StringIO(s).readline))
    except (tokenize.TokenError, IndentationError, SyntaxError):
        return s
    out, prev = [], None
    bo_qua = (tokenize.NEWLINE, tokenize.NL, tokenize.ENDMARKER, tokenize.INDENT, tokenize.DEDENT)
    for t in toks:
        if t.type in bo_qua:
            continue
        if prev is not None:
            pe = prev.type == tokenize.NUMBER or (prev.type == tokenize.OP and prev.string == ")")
            ce = ((t.type == tokenize.NAME and t.string not in _TU_KHOA_PY)
                  or t.type == tokenize.NUMBER
                  or (t.type == tokenize.OP and t.string == "("))
            if pe and ce:
                out.append("*")
        out.append(t.string)
        prev = t
    return " ".join(out)


def tien_xu_ly(src):
    """Trả về (biểu_thức_python, kiểu, vế_trái, vế_phải)."""
    s = str(src).strip()
    if not s:
        raise LoiBieuThuc("biểu thức rỗng")
    for k, v in _THAY_KY_TU.items():
        s = s.replace(k, v)
    s = re.sub(r"∛\s*\(", "cbrt(", s)
    s = re.sub(r"∛\s*([A-Za-z_]\w*|\d+(?:\.\d+)?)", r"cbrt(\1)", s)
    s = re.sub(r"√\s*\(", "sqrt(", s)
    s = re.sub(r"√\s*([A-Za-z_]\w*|\d+(?:\.\d+)?)", r"sqrt(\1)", s)
    s = _thay_khung_tuyet_doi(s)
    s = _thay_giai_thua(s)
    s = s.replace("^", "**")
    s = re.sub(r"(?<=\d),(?=\d)", ".", s) if not re.search(r"[(\[,]\s*\d+,\d+\s*[)\]]", s) and re.fullmatch(r"[\d,+\-*/ ()xX.]*", s) else s
    kieu, vt, vp = "ham", None, None
    tach = _tach_phuong_trinh(s)
    if tach is not None:
        vt, vp = tach[0].strip(), tach[1].strip()
        if not vt or not vp:
            raise LoiBieuThuc("thiếu một vế của phương trình")
        if vt.replace(" ", "") in ("y", "f(x)", "f", "F(x)", "F", "y(x)"):
            s = vp
        elif vp.replace(" ", "") in ("y", "f(x)", "f", "F(x)", "F"):
            s = vt
        else:
            s = "(%s) - (%s)" % (vt, vp)
            kieu = "phuong_trinh"
    s = _nhan_ngam(s)
    return s, kieu, vt, vp


# ---------------------------------------------------------------------------
#  6.2  Kiểm tra an toàn + biến đổi AST
# ---------------------------------------------------------------------------
_AST_OK = (
    ast.Expression, ast.BinOp, ast.UnaryOp, ast.BoolOp, ast.Compare, ast.IfExp, ast.Call,
    ast.Name, ast.Constant, ast.Tuple, ast.List, ast.Set, ast.Subscript, ast.Slice,
    ast.Lambda, ast.arguments, ast.arg, ast.ListComp, ast.GeneratorExp, ast.SetComp,
    ast.comprehension, ast.Starred, ast.keyword, ast.Attribute, ast.Dict,
    ast.operator, ast.unaryop, ast.boolop, ast.cmpop, ast.expr_context,
)


def _kiem_tra_ast(cay):
    for n in ast.walk(cay):
        if not isinstance(n, _AST_OK):
            raise LoiBieuThuc("cú pháp không được hỗ trợ: %s" % type(n).__name__)
        if isinstance(n, ast.Name) and n.id.startswith("__"):
            raise LoiBieuThuc("tên không hợp lệ: %s" % n.id)
        if isinstance(n, ast.Attribute) and n.attr.startswith("_"):
            raise LoiBieuThuc("không được truy cập thuộc tính riêng: %s" % n.attr)
        if isinstance(n, ast.Constant) and isinstance(n.value, (bytes,)):
            raise LoiBieuThuc("hằng bytes không hỗ trợ")


class _BienDoi(ast.NodeTransformer):
    """a**b -> _luythua(a,b) ; a/b -> _chia(a,b) ; hằng số thập phân -> chính xác."""

    def __init__(self, ctx):
        self.ctx = ctx
        self.hang = {}

    def _hang(self, gia_tri):
        ten = "_k%d" % len(self.hang)
        self.hang[ten] = gia_tri
        return ast.Name(id=ten, ctx=ast.Load())

    def visit_BinOp(self, node):
        self.generic_visit(node)
        if isinstance(node.op, ast.Pow):
            return ast.copy_location(
                ast.Call(func=ast.Name(id="_luythua", ctx=ast.Load()), args=[node.left, node.right], keywords=[]), node)
        if isinstance(node.op, ast.Div):
            return ast.copy_location(
                ast.Call(func=ast.Name(id="_chia", ctx=ast.Load()), args=[node.left, node.right], keywords=[]), node)
        return node

    def visit_Constant(self, node):
        v = node.value
        b = self.ctx.backend
        if isinstance(v, bool) or v is None or isinstance(v, str):
            return node
        if isinstance(v, float):
            if v != v or math.isinf(v):
                return node
            if b == "py":
                if CFG.hang_thap_phan_chinh_xac:
                    return ast.copy_location(self._hang(Fraction(repr(v))), node)
                return node
            if b == "mp":
                return ast.copy_location(self._hang(mp.mpf(repr(v))), node)
            return ast.copy_location(self._hang(sy.Rational(repr(v)) if abs(v) < 1e300 else sy.Float(repr(v))), node)
        if isinstance(v, complex):
            if b == "py":
                return node
            if b == "mp":
                return ast.copy_location(self._hang(mp.mpc(0, mp.mpf(repr(v.imag)))), node)
            return ast.copy_location(self._hang(sy.Float(v.imag) * sy.I), node)
        if isinstance(v, int) and b == "sym":
            return ast.copy_location(self._hang(sy.Integer(v)), node)
        return node


def _ten_tu_do(cay):
    """Các tên được dùng nhưng không được ràng buộc bởi lambda / comprehension."""
    rang = set()
    for n in ast.walk(cay):
        if isinstance(n, ast.arg):
            rang.add(n.arg)
        elif isinstance(n, ast.Name) and isinstance(n.ctx, ast.Store):
            rang.add(n.id)
    dung = []
    for n in ast.walk(cay):
        if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Load) and n.id not in rang:
            if n.id not in dung:
                dung.append(n.id)
    return dung


# ---------------------------------------------------------------------------
#  6.3  Chuyển đổi kiểu giữa các backend
# ---------------------------------------------------------------------------
def _la_mp(v):
    return mp is not None and isinstance(v, (mp.mpf, mp.mpc))


def _la_sy(v):
    return sy is not None and isinstance(v, sy.Basic)


def _sang_mp(v):
    if isinstance(v, bool):
        return int(v)
    if isinstance(v, Fraction):
        return mp.mpf(v.numerator) / v.denominator
    if isinstance(v, Decimal):
        return mp.mpf(str(v))
    if isinstance(v, (list, tuple)):
        return type(v)(_sang_mp(t) for t in v)
    if np is not None and isinstance(v, np.generic):
        return _sang_mp(v.item())
    if _la_sy(v):
        try:
            return mp.mpmathify(sy.N(v, CFG.dps))
        except Exception:
            return mp.mpmathify(complex(v))
    return v


def _sang_sy(v):
    if isinstance(v, bool):
        return sy.Integer(int(v))
    if isinstance(v, int):
        return sy.Integer(v)
    if isinstance(v, Fraction):
        return sy.Rational(v.numerator, v.denominator)
    if isinstance(v, float):
        if v == INF:
            return sy.oo
        if v == -INF:
            return -sy.oo
        if v != v:
            return sy.nan
        return sy.Float(v, 17)
    if isinstance(v, complex):
        return sy.Float(v.real, 17) + sy.I * sy.Float(v.imag, 17)
    if _la_mp(v):
        return sy.sympify(v)
    return v


def _tu_mp(v):
    """Kết quả mpmath -> kiểu Python nếu vừa float/complex, ngược lại giữ mpf/mpc."""
    if isinstance(v, mp.mpf):
        if mp.isnan(v):
            return NAN
        if mp.isinf(v):
            return INF if v > 0 else -INF
        if v == 0:
            return 0.0
        try:
            f = float(v)
        except (OverflowError, ValueError):
            return v
        if math.isinf(f) or f == 0.0:
            return v
        return f
    if isinstance(v, mp.mpc):
        r, i = _tu_mp(v.real), _tu_mp(v.imag)
        if isinstance(r, float) and isinstance(i, float):
            return complex(r, i)
        return v
    return v


def _chuan_pq(fr):
    """Fraction -> int nếu mẫu = 1."""
    if isinstance(fr, Fraction) and fr.denominator == 1:
        return fr.numerator
    return fr


def _inroot(n, k):
    """Căn bậc k nguyên (làm tròn xuống) của số nguyên n >= 0."""
    if n < 2:
        return n
    if k == 1:
        return n
    if k == 2:
        return math.isqrt(n)
    x = 1 << (-(-n.bit_length() // k))
    while True:
        y = ((k - 1) * x + n // x ** (k - 1)) // k
        if y >= x:
            return x
        x = y


def _can_huu_ti(a, k):
    """Căn bậc k chính xác của số hữu tỉ không âm; None nếu không chính xác."""
    if isinstance(a, int):
        a = Fraction(a)
    if a < 0 or k < 1:
        return None
    if k > 4096:
        return None
    n, d = a.numerator, a.denominator
    if n.bit_length() > 20000 or d.bit_length() > 20000:
        return None
    rn, rd = _inroot(n, k), _inroot(d, k)
    if rn ** k == n and rd ** k == d:
        return _chuan_pq(Fraction(rn, rd))
    return None


def _log_chinh_xac(x, b):
    """log_b(x) chính xác (số hữu tỉ) khi x = b^k ; ngược lại None. x,b hữu tỉ dương, b != 1."""
    try:
        x, b = Fraction(x), Fraction(b)
    except (TypeError, ValueError):
        return None
    if x <= 0 or b <= 0 or b == 1:
        return None
    if x == 1:
        return 0
    try:
        k = round(math.log(float(x)) / math.log(float(b)))
    except (OverflowError, ValueError, ZeroDivisionError):
        return None
    if k == 0 or abs(k) > 100000:
        return None
    try:
        if b ** k == x:
            return int(k)
    except (OverflowError, ZeroDivisionError):
        return None
    return None


# ---------------------------------------------------------------------------
#  6.4  Xây dựng namespace theo backend
# ---------------------------------------------------------------------------
_KHONG_CO_MP = "hàm này cần thư viện mpmath (pip install mpmath)"

# (tên, math, cmath, mpmath, sympy) — "" nghĩa là dùng cùng tên, None nghĩa là không có
_BANG_CO_BAN = [
    ("sin", "sin", "sin", "sin", "sin"), ("cos", "cos", "cos", "cos", "cos"),
    ("tan", "tan", "tan", "tan", "tan"), ("asin", "asin", "asin", "asin", "asin"),
    ("acos", "acos", "acos", "acos", "acos"), ("atan", "atan", "atan", "atan", "atan"),
    ("sinh", "sinh", "sinh", "sinh", "sinh"), ("cosh", "cosh", "cosh", "cosh", "cosh"),
    ("tanh", "tanh", "tanh", "tanh", "tanh"), ("asinh", "asinh", "asinh", "asinh", "asinh"),
    ("acosh", "acosh", "acosh", "acosh", "acosh"), ("atanh", "atanh", "atanh", "atanh", "atanh"),
    ("exp", "exp", "exp", "exp", "exp"),
    ("expm1", "expm1", None, "expm1", None),
    ("log1p", "log1p", None, "log1p", None),
    ("atan2", "atan2", None, "atan2", "atan2"),
    ("hypot", "hypot", None, "hypot", None),
    ("sec", None, None, "sec", "sec"), ("csc", None, None, "csc", "csc"), ("cot", None, None, "cot", "cot"),
    ("sech", None, None, "sech", "sech"), ("csch", None, None, "csch", "csch"), ("coth", None, None, "coth", "coth"),
    ("asec", None, None, "asec", "asec"), ("acsc", None, None, "acsc", "acsc"), ("acot", None, None, "acot", "acot"),
    ("asech", None, None, "asech", "asech"), ("acsch", None, None, "acsch", "acsch"), ("acoth", None, None, "acoth", "acoth"),
    ("sinpi", None, None, "sinpi", None), ("cospi", None, None, "cospi", None),
]
_ALIAS_TEN = {
    "arcsin": "asin", "arccos": "acos", "arctan": "atan", "arcsinh": "asinh", "arccosh": "acosh",
    "arctanh": "atanh", "arsinh": "asinh", "arcosh": "acosh", "artanh": "atanh",
    "arcsec": "asec", "arccsc": "acsc", "arccot": "acot", "tg": "tan", "cotg": "cot", "ctg": "cot",
    "arctg": "atan", "arccotg": "acot", "sh": "sinh", "ch": "cosh", "th": "tanh",
    "sqr": "sqrt", "can": "sqrt", "mu": "exp", "mod_": "abs", "tuyet_doi": "abs",
    "phan_nguyen": "floor", "giai_thua": "factorial", "tbc": "mean", "tb": "mean",
    "gamma_ham": "gamma", "ucln": "gcd", "bcnn": "lcm", "to_hop": "comb", "chinh_hop": "perm",
    "argument": "arg", "phase": "arg", "real": "re", "imag": "im", "conjugate": "conj",
    "sgn": "sign", "ceiling": "ceil", "binomial": "comb", "nguyen_to": "isprime", "ln_gamma": "loggamma",
    "lgamma": "loggamma", "rad": "radians", "deg": "degrees", "chuan": "norm",
}

# hàm đặc biệt: (tên, mpmath, math, sympy)
_BANG_DAC_BIET = [
    ("gamma", "gamma", "gamma", "gamma"), ("loggamma", "loggamma", None, "loggamma"),
    ("digamma", "digamma", None, "digamma"), ("psi", "psi", None, "polygamma"),
    ("beta", "beta", None, "beta"), ("zeta", "zeta", None, "zeta"),
    ("erf", "erf", "erf", "erf"), ("erfc", "erfc", "erfc", "erfc"), ("erfi", "erfi", None, "erfi"),
    ("erfinv", "erfinv", None, "erfinv"), ("lambertw", "lambertw", None, "LambertW"),
    ("besselj", "besselj", None, "besselj"), ("bessely", "bessely", None, "bessely"),
    ("besseli", "besseli", None, "besseli"), ("besselk", "besselk", None, "besselk"),
    ("hankel1", "hankel1", None, "hankel1"), ("hankel2", "hankel2", None, "hankel2"),
    ("airyai", "airyai", None, "airyai"), ("airybi", "airybi", None, "airybi"),
    ("ellipk", "ellipk", None, "elliptic_k"), ("ellipe", "ellipe", None, "elliptic_e"),
    ("ellipf", "ellipf", None, "elliptic_f"), ("agm", "agm", None, None),
    ("legendre", "legendre", None, "legendre"), ("chebyt", "chebyt", None, "chebyshevt"),
    ("chebyu", "chebyu", None, "chebyshevu"), ("hermite", "hermite", None, "hermite"),
    ("laguerre", "laguerre", None, "laguerre"), ("gammainc", "gammainc", None, "lowergamma"),
    ("expint", "expint", None, "expint"), ("ei", "ei", None, "Ei"), ("li", "li", None, "li"),
    ("si", "si", None, "Si"), ("ci", "ci", None, "Ci"), ("shi", "shi", None, "Shi"), ("chi", "chi", None, "Chi"),
    ("fresnels", "fresnels", None, "fresnels"), ("fresnelc", "fresnelc", None, "fresnelc"),
    ("polylog", "polylog", None, "polylog"), ("hyp2f1", "hyp2f1", None, None),
    ("hyp1f1", "hyp1f1", None, None), ("hyp0f1", "hyp0f1", None, None),
    ("bernoulli", "bernoulli", None, "bernoulli"), ("eulernum", "eulernum", None, "euler"),
    ("harmonic", "harmonic", None, "harmonic"), ("bell", "bell", None, "bell"),
    ("stirling1", "stirling1", None, None), ("stirling2", "stirling2", None, None),
    ("dirichlet_eta", "altzeta", None, "dirichlet_eta"), ("lerchphi", "lerchphi", None, "lerchphi"),
    ("sinc", "sinc", None, "sinc"), ("nsinc", "sincpi", None, None),
    ("catalan_n", None, None, "catalan"), ("clausen", "clsin", None, None),
    ("kleinj", "kleinj", None, None), ("barnesg", "barnesg", None, None),
    ("cbrt_", "cbrt", "cbrt", None),
]


def _boc_py(ctx, ten, f_thuc, f_phuc, f_mp):
    """Hàm đa hình cho backend py: thực -> (lỗi miền) -> phức; tràn số -> mpmath."""
    def ham(*a):
        a = tuple(float(v) if isinstance(v, Fraction) else v for v in a)
        if f_mp is not None and any(_la_mp(v) for v in a):
            return f_mp(*[_sang_mp(v) for v in a])
        co_phuc = any(isinstance(v, complex) for v in a)
        che = ctx.che_do
        if che == "phuc" or co_phuc:
            if f_phuc is not None:
                try:
                    return f_phuc(*a)
                except OverflowError:
                    if f_mp is not None:
                        return _tu_mp(f_mp(*[_sang_mp(v) for v in a]))
                    raise
            if f_mp is not None:
                return _tu_mp(f_mp(*[_sang_mp(v) for v in a]))
            if f_thuc is not None and not co_phuc:
                return f_thuc(*a)
            raise ValueError("%s: không hỗ trợ đối số phức" % ten)
        if f_thuc is None:
            if f_mp is not None:
                return _tu_mp(f_mp(*[_sang_mp(v) for v in a]))
            raise ValueError("%s: thiếu thư viện" % ten)
        try:
            return f_thuc(*a)
        except OverflowError:
            if f_mp is not None:
                return _tu_mp(f_mp(*[_sang_mp(v) for v in a]))
            raise
        except ValueError:
            if che == "tu_dong":
                if f_phuc is not None:
                    return f_phuc(*a)
                if f_mp is not None:
                    return _tu_mp(f_mp(*[_sang_mp(v) for v in a]))
            raise
    ham.__name__ = ten
    return ham


def _boc_mp(ten, f_mp):
    def ham(*a):
        return f_mp(*[_sang_mp(v) for v in a])
    ham.__name__ = ten
    return ham


def _boc_sy(ten, f_sy):
    def ham(*a):
        return f_sy(*[_sang_sy(v) for v in a])
    ham.__name__ = ten
    return ham


def _boc_dac_biet(ctx, ten, f_mp, f_math, f_sy):
    """Hàm đặc biệt (Gamma, Bessel, zeta ...): mpmath là chính, math/scipy dự phòng."""
    if ctx.backend == "mp":
        if f_mp is None:
            raise_ = _khong_co(ten)
            return raise_
        return _boc_mp(ten, f_mp)
    if ctx.backend == "sym":
        if f_sy is not None:
            return _boc_sy(ten, f_sy)
        if f_mp is not None:
            def ham_sy(*a):
                return _sang_sy(_tu_mp(f_mp(*[_sang_mp(v) for v in a])))
            ham_sy.__name__ = ten
            return ham_sy
        return _khong_co(ten)

    def ham(*a):
        a = tuple(float(v) if isinstance(v, Fraction) else v for v in a)
        if f_mp is not None and any(_la_mp(v) for v in a):
            return f_mp(*[_sang_mp(v) for v in a])
        co_phuc = any(isinstance(v, complex) for v in a)
        # đường nhanh cho số thực
        if f_math is not None and not co_phuc and ctx.che_do != "phuc":
            try:
                return f_math(*a)
            except OverflowError:
                pass
            except ValueError:
                if ctx.che_do == "thuc" and ten != "gamma":
                    raise
        if f_mp is None:
            raise ValueError("%s: cần thư viện mpmath" % ten)
        with mp.workdps(30):
            r = f_mp(*[_sang_mp(v) for v in a])
        r = _tu_mp(r)
        return r
    ham.__name__ = ten
    return ham


def _khong_co(ten):
    def ham(*a):
        raise ValueError("%s: cần thư viện mpmath (pip install mpmath)" % ten)
    ham.__name__ = ten
    return ham


def xay_ns(ctx):
    """Dựng namespace (globals) cho eval theo backend."""
    B = ctx.backend
    ns = {}
    M = {}                      # bảng hàm sẽ nạp vào ns

    # ------------------------------------------------------------ hằng số
    if B == "py":
        hang = dict(pi=math.pi, e=math.e, tau=math.tau, phi=(1 + 5 ** 0.5) / 2, inf=INF, nan=NAN,
                    i=1j, j=1j, euler_gamma=0.5772156649015329, catalan=0.915965594177219,
                    glaisher=1.2824271291006226, khinchin=2.6854520010653064, apery=1.2020569031595942)
    elif B == "mp":
        hang = dict(pi=mp.pi, e=mp.e, tau=2 * mp.pi, phi=mp.phi, inf=mp.inf, nan=mp.nan,
                    i=mp.mpc(0, 1), j=mp.mpc(0, 1), euler_gamma=mp.euler, catalan=mp.catalan,
                    glaisher=mp.glaisher, khinchin=mp.khinchin, apery=mp.apery)
    else:
        hang = dict(pi=sy.pi, e=sy.E, tau=2 * sy.pi, phi=sy.GoldenRatio, inf=sy.oo, nan=sy.nan,
                    i=sy.I, j=sy.I, euler_gamma=sy.EulerGamma, catalan=sy.Catalan,
                    glaisher=sy.Float(1.2824271291006226, 17), khinchin=sy.Float(2.6854520010653064, 17),
                    apery=sy.zeta(3))
    M.update(hang)
    ns_pi, ns_e = hang["pi"], hang["e"]

    # ------------------------------------------------------------ hàm cơ bản
    for ten, f_math, f_cmath, f_mpn, f_syn in _BANG_CO_BAN:
        fm = getattr(math, f_math, None) if f_math else None
        fc = getattr(cmath, f_cmath, None) if f_cmath else None
        fp = getattr(mp, f_mpn, None) if (f_mpn and mp is not None) else None
        fs = getattr(sy, f_syn, None) if (f_syn and sy is not None) else None
        if B == "py":
            M[ten] = _boc_py(ctx, ten, fm, fc, fp)
        elif B == "mp":
            M[ten] = _boc_mp(ten, fp) if fp else _khong_co(ten)
        else:
            M[ten] = _boc_sy(ten, fs) if fs else (_boc_mp_sang_sy(ten, fp) if fp else _khong_co(ten))

    # ------------------------------------------------------------ hàm đặc biệt
    for ten, n_mp, n_math, n_sy in _BANG_DAC_BIET:
        f_mpn = getattr(mp, n_mp, None) if (n_mp and mp is not None) else None
        f_ma = getattr(math, n_math, None) if n_math else None
        f_sn = getattr(sy, n_sy, None) if (n_sy and sy is not None) else None
        if ten == "cbrt_":
            continue
        M[ten] = _boc_dac_biet(ctx, ten, f_mpn, f_ma, f_sn)
    # sinc mặc định: sin(x)/x
    # (mp.sinc = sin(x)/x, đã nạp ở trên)

    # ------------------------------------------------------------ sqrt / cbrt / root
    def _den_so_thuc(v):
        return isinstance(v, (int, Fraction)) and not isinstance(v, bool)

    base_sqrt = M.pop("sqrt", None)
    if base_sqrt is None:
        base_sqrt = _boc_py(ctx, "sqrt", math.sqrt, cmath.sqrt, getattr(mp, "sqrt", None) if mp else None) if B == "py" else (
            _boc_mp("sqrt", mp.sqrt) if B == "mp" else _boc_sy("sqrt", sy.sqrt))
    # (base_sqrt chưa tồn tại vì sqrt không nằm trong bảng cơ bản -> tạo ở đây)

    def sqrt(v):
        if B == "py" and _den_so_thuc(v):
            if v >= 0:
                r = _can_huu_ti(v, 2)
                if r is not None:
                    return r
            elif ctx.che_do != "thuc":
                r = _can_huu_ti(-v, 2)
                if r is not None:
                    return complex(0, float(r)) if isinstance(r, (int, Fraction)) and abs(r) < 2 ** 52 else base_sqrt(v)
        return base_sqrt(v)
    M["sqrt"] = sqrt

    def cbrt(v):
        if B == "py":
            if _den_so_thuc(v):
                r = _can_huu_ti(abs(v), 3)
                if r is not None:
                    return r if v >= 0 else -r
            if isinstance(v, complex):
                return cmath.exp(cmath.log(v) / 3) if v != 0 else 0j
            if isinstance(v, float) or _den_so_thuc(v):
                return math.cbrt(float(v))
            if _la_mp(v):
                return -mp.cbrt(-v) if (isinstance(v, mp.mpf) and v < 0) else mp.cbrt(v)
        if B == "mp":
            v = _sang_mp(v)
            if isinstance(v, mp.mpf) and v < 0:
                return -mp.cbrt(-v)
            return mp.cbrt(v)
        v = _sang_sy(v)
        return sy.real_root(v, 3) if (v.is_real if hasattr(v, "is_real") else False) else sy.root(v, 3)
    M["cbrt"] = cbrt

    def root(v, n):
        n = _ep_nguyen(n, "root")
        if n == 0:
            raise ValueError("root: bậc 0")
        if n < 0:
            return _chia(1, root(v, -n))
        if n == 1:
            return v
        if n == 2:
            return sqrt(v)
        if n == 3:
            return cbrt(v)
        if _den_so_thuc(v) and B == "py":
            if v >= 0:
                r = _can_huu_ti(v, n)
                if r is not None:
                    return r
            elif n % 2 == 1:
                r = _can_huu_ti(-v, n)
                if r is not None:
                    return -r
        if _den_so_thuc(v) or isinstance(v, float):
            if v < 0 and n % 2 == 1 and ctx.che_do != "phuc":
                return -_luythua(-v, _chia(1, n))
        return _luythua(v, _chia(1, n))
    M["root"] = root
    M["nthroot"] = root

    # ------------------------------------------------------------ lũy thừa / chia
    def _luythua(a, b):
        che = ctx.che_do
        # ---- sympy ----
        if B == "sym":
            a, b = _sang_sy(a), _sang_sy(b)
            if che == "thuc" and CFG.can_bac_le_thuc and a.is_negative and b.is_Rational and not b.is_Integer and b.q % 2 == 1:
                kq = (-a) ** b
                return -kq if b.p % 2 else kq
            if a == 0 and (b.is_negative or b == 0 and False):
                raise ZeroDivisionError("0 mũ âm")
            return a ** b
        # ---- mpmath ----
        if B == "mp":
            a, b = _sang_mp(a), _sang_mp(b)
            if isinstance(a, int) and isinstance(b, int):
                if b >= 0:
                    return a ** b
                if a == 0:
                    raise ZeroDivisionError("0 mũ âm")
                return mp.mpf(1) / mp.mpf(a) ** (-b) if abs(a) != 1 else a ** b
            if _la_mp(a) and isinstance(a, mp.mpf) and a == 0 and isinstance(b, mp.mpf) and b < 0:
                raise ZeroDivisionError("0 mũ âm")
            if che == "thuc" and CFG.can_bac_le_thuc and isinstance(a, (int, mp.mpf)) and a < 0 and isinstance(b, mp.mpf):
                fr = _frac_don_gian(b)
                if fr is not None and fr.denominator % 2 == 1:
                    kq = (-a) ** b
                    return -kq if fr.numerator % 2 else kq
            if isinstance(a, int) and isinstance(b, mp.mpf) and a == 0:
                if b < 0:
                    raise ZeroDivisionError("0 mũ âm")
            return a ** b
        # ---- py ----
        if _la_mp(a) or _la_mp(b):
            a, b = _sang_mp(a), _sang_mp(b)
            return a ** b
        ia = isinstance(a, int) and not isinstance(a, bool)
        ib = isinstance(b, int) and not isinstance(b, bool)
        if isinstance(a, bool):
            a, ia = int(a), True
        if isinstance(b, bool):
            b, ib = int(b), True
        if ia and ib:
            if b >= 0:
                if a not in (0, 1, -1) and abs(a).bit_length() * b > 3_000_000:
                    if mp is not None:
                        with mp.workdps(30):
                            return mp.mpf(a) ** b
                    raise OverflowError("số quá lớn")
                return a ** b
            if a == 0:
                raise ZeroDivisionError("0 mũ âm")
            if (-b) * abs(a).bit_length() > 3_000_000:
                if mp is not None:
                    with mp.workdps(30):
                        return mp.mpf(a) ** b
                raise OverflowError("số quá lớn")
            return _chuan_pq(Fraction(1, a ** (-b))) if a > 0 or b % 2 == 0 else _chuan_pq(Fraction(-1, (-a) ** (-b)))
        ra = isinstance(a, (int, Fraction))
        rb = isinstance(b, (int, Fraction))
        if ra and isinstance(b, int):
            return _chuan_pq(Fraction(a) ** b) if a != 0 or b >= 0 else _raise_zero()
        if ra and isinstance(b, Fraction):
            if b.denominator == 1:
                return _luythua(a, int(b))
            p, q = b.numerator, b.denominator
            if a == 0:
                if b > 0:
                    return 0
                raise ZeroDivisionError("0 mũ âm")
            if a > 0:
                r = _can_huu_ti(a, q)
                if r is not None:
                    return _luythua(r, p)
            elif q % 2 == 1 and (che == "thuc" and CFG.can_bac_le_thuc):
                r = _can_huu_ti(-a, q)
                if r is not None:
                    return _luythua(-r, p)
                return -(float(-a) ** (p / q)) if p % 2 else float(-a) ** (p / q)
            if a < 0:
                if che == "thuc":
                    raise ValueError("lũy thừa không nguyên của số âm (ngoài miền thực)")
                return _mu_phuc_cuc(a, p, q)
            try:
                return float(a) ** float(b)
            except OverflowError:
                if mp is not None:
                    with mp.workdps(30):
                        return mp.mpf(a.numerator if isinstance(a, Fraction) else a) / (a.denominator if isinstance(a, Fraction) else 1) ** (mp.mpf(p) / q)
                raise
        # ---- có float / complex ----
        if isinstance(a, Fraction):
            a = float(a)
        if isinstance(b, Fraction):
            b = float(b)
        if isinstance(a, int):
            try:
                a = float(a)
            except OverflowError:
                if mp is not None:
                    return _sang_mp(a) ** _sang_mp(b)
                raise
        if isinstance(b, int):
            try:
                b = float(b) if not isinstance(a, complex) else b
            except OverflowError:
                raise
        if isinstance(a, float) and isinstance(b, float):
            if a < 0 and b == b and not math.isinf(b) and not b.is_integer():
                if che == "thuc":
                    fr = _frac_don_gian(b)
                    if fr is not None and fr.denominator % 2 == 1 and CFG.can_bac_le_thuc:
                        kq = (-a) ** b
                        return -kq if fr.numerator % 2 else kq
                    raise ValueError("lũy thừa không nguyên của số âm (ngoài miền thực)")
                if che == "phuc" or True:
                    return _mu_phuc_float(a, b)
            if a == 0.0 and b < 0:
                raise ZeroDivisionError("0 mũ âm")
        try:
            r = a ** b
        except OverflowError:
            if mp is not None and not isinstance(a, complex) and not isinstance(b, complex):
                with mp.workdps(30):
                    return mp.mpf(a) ** mp.mpf(b)
            raise
        return r

    def _raise_zero():
        raise ZeroDivisionError("0 mũ âm")

    def _chia(a, b):
        if B == "sym":
            a, b = _sang_sy(a), _sang_sy(b)
            if b == 0:
                raise ZeroDivisionError("chia cho 0")
            return a / b
        if B == "mp":
            a, b = _sang_mp(a), _sang_mp(b)
            if isinstance(a, int) and isinstance(b, int):
                if b == 0:
                    raise ZeroDivisionError("chia cho 0")
                if a % b == 0:
                    return a // b
                return mp.mpf(a) / b
            if b == 0:
                raise ZeroDivisionError("chia cho 0")
            return a / b
        ia = isinstance(a, int) and not isinstance(a, bool)
        ib = isinstance(b, int) and not isinstance(b, bool)
        if CFG.chia_chinh_xac and (ia or isinstance(a, Fraction)) and (ib or isinstance(b, Fraction)):
            if b == 0:
                raise ZeroDivisionError("chia cho 0")
            return _chuan_pq(Fraction(a) / Fraction(b))
        if _la_mp(a) or _la_mp(b):
            a, b = _sang_mp(a), _sang_mp(b)
            if b == 0:
                raise ZeroDivisionError("chia cho 0")
            return a / b
        try:
            return a / b
        except OverflowError:
            if mp is not None:
                return _sang_mp(a) / _sang_mp(b)
            raise

    # ------------------------------------------------------------ log
    def _ln_co_so(v):
        """ln(v) theo backend (không xử lý chính xác)."""
        if B == "py":
            return _boc_py(ctx, "ln", math.log, cmath.log, getattr(mp, "log", None) if mp else None)(v)
        if B == "mp":
            v = _sang_mp(v)
            if v == 0:
                raise ValueError("log(0) không xác định")
            return mp.log(v)
        v = _sang_sy(v)
        if v == 0:
            raise ValueError("log(0) không xác định")
        return sy.log(v)

    def ln(v):
        if B == "py" and isinstance(v, (int, Fraction)):
            if v == 1:
                return 0
            if v == 0:
                raise ValueError("log(0) không xác định")
            if isinstance(v, int) and v > 0 and v.bit_length() > 1000:
                return math.log(v)
        return _ln_co_so(v)

    def log_co_so(v, b):
        if B == "py" and isinstance(v, (int, Fraction)) and isinstance(b, (int, Fraction)):
            r = _log_chinh_xac(v, b)
            if r is not None:
                return r
        return _chia(_ln_co_so(v), _ln_co_so(b))

    def log(v, b=None):
        if b is None:
            return ln(v) if ctx.log_mac_dinh == "e" else log_co_so(v, 10)
        return log_co_so(v, b)

    M["ln"] = ln
    M["log"] = log
    M["lg"] = lambda v: log_co_so(v, 10)
    M["log10"] = M["lg"]
    M["log2"] = lambda v: log_co_so(v, 2)
    M["logb"] = log_co_so
    M["exp2"] = lambda v: _luythua(2, v)
    M["exp10"] = lambda v: _luythua(10, v)

    # ------------------------------------------------------------ số / dấu / phần nguyên
    def sign(v):
        if isinstance(v, (int, Fraction, float)):
            return (v > 0) - (v < 0)
        if isinstance(v, complex):
            return v / abs(v) if v != 0 else 0
        if _la_mp(v):
            if isinstance(v, mp.mpc):
                return v / abs(v) if v != 0 else 0
            return int(mp.sign(v))
        return sy.sign(v)
    M["sign"] = sign

    def _can_thuc(v, ten):
        if isinstance(v, complex):
            if v.imag != 0:
                raise ValueError("%s: cần số thực" % ten)
            return v.real
        if _la_mp(v) and isinstance(v, mp.mpc):
            if v.imag != 0:
                raise ValueError("%s: cần số thực" % ten)
            return v.real
        return v

    def floor(v):
        v = _can_thuc(v, "floor")
        if _la_mp(v):
            return int(mp.floor(v))
        if _la_sy(v):
            return sy.floor(v)
        return math.floor(v)

    def ceil(v):
        v = _can_thuc(v, "ceil")
        if _la_mp(v):
            return int(mp.ceil(v))
        if _la_sy(v):
            return sy.ceiling(v)
        return math.ceil(v)

    def trunc(v):
        v = _can_thuc(v, "trunc")
        if _la_mp(v):
            return int(v)
        if _la_sy(v):
            return sy.floor(v) if v >= 0 else sy.ceiling(v)
        return math.trunc(v)

    def frac(v):
        return v - floor(v)

    def lam_tron(v, n=0):
        if isinstance(v, (int, Fraction)) and not isinstance(v, bool):
            q = Fraction(v) * Fraction(10) ** n
            r = math.floor(q + Fraction(1, 2))
            return _chuan_pq(Fraction(r) / Fraction(10) ** n)
        return round(v, n)

    M.update(floor=floor, ceil=ceil, trunc=trunc, frac=frac, lam_tron=lam_tron, round_half_up=lam_tron)

    def heaviside(v, h0=Fraction(1, 2)):
        v = _can_thuc(v, "heaviside")
        return 0 if v < 0 else (1 if v > 0 else h0)
    M["heaviside"] = heaviside

    # ------------------------------------------------------------ phức
    def re_(v):
        if isinstance(v, complex):
            return v.real
        if _la_mp(v):
            return mp.re(v)
        if _la_sy(v):
            return sy.re(v)
        return v

    def im_(v):
        if isinstance(v, complex):
            return v.imag
        if _la_mp(v):
            return mp.im(v)
        if _la_sy(v):
            return sy.im(v)
        return 0

    def conj(v):
        if isinstance(v, complex):
            return v.conjugate()
        if _la_mp(v):
            return mp.conj(v)
        if _la_sy(v):
            return sy.conjugate(v)
        return v

    def arg(v):
        if isinstance(v, (int, Fraction, float)):
            return 0 if v >= 0 else (math.pi if B == "py" else ns_pi)
        if isinstance(v, complex):
            return cmath.phase(v)
        if _la_mp(v):
            return mp.arg(v)
        return sy.arg(v)

    def norm(v):
        return abs(v)

    def cis(t):
        return M["exp"](_nhan_i(t))

    def _nhan_i(t):
        return t * M["i"]

    def rect(r, t):
        return r * cis(t)

    def polar(v):
        return (abs(v), arg(v))

    M.update(re=re_, im=im_, conj=conj, arg=arg, norm=norm, cis=cis, rect=rect, polar=polar)

    # ------------------------------------------------------------ giai thừa, tổ hợp, số học
    def factorial(v):
        if isinstance(v, bool):
            v = int(v)
        if isinstance(v, (int, Fraction, float)) and (not isinstance(v, float) or v.is_integer()) and (not isinstance(v, Fraction) or v.denominator == 1):
            n = int(v)
            if n < 0:
                raise ValueError("giai thừa của số nguyên âm không xác định (cực điểm)")
            if n > 200000:
                if mp is not None:
                    with mp.workdps(30):
                        return mp.factorial(n)
                raise OverflowError("giai thừa quá lớn")
            return math.factorial(n)
        if B == "py":
            if isinstance(v, (int, Fraction, float)):
                return M["gamma"](float(v) + 1)
            return M["gamma"](v + 1)
        return M["gamma"](_chia(1, 1) * v + 1)
    M["factorial"] = factorial
    M["fact"] = factorial

    def fact2(v):
        n = _ep_nguyen(v, "fact2")
        if n < -1:
            raise ValueError("fact2: đối số < -1")
        r = 1
        while n > 1:
            r *= n
            n -= 2
        return r
    M["fact2"] = fact2

    def comb(n, k):
        if isinstance(n, (int,)) and isinstance(k, int):
            if k < 0 or n < 0:
                return 0
            if min(k, n - k) > 50000 and n > 100000:
                if mp is not None:
                    with mp.workdps(30):
                        return mp.binomial(n, k)
                raise OverflowError("comb: quá lớn")
            return math.comb(n, k)
        try:
            ni, ki = _ep_nguyen(n, "comb"), _ep_nguyen(k, "comb")
            if ni >= 0:
                return math.comb(ni, ki) if ki >= 0 else 0
        except ValueError:
            pass
        return _chia(M["gamma"](n + 1), M["gamma"](k + 1) * M["gamma"](n - k + 1))

    def perm(n, k=None):
        n_ = _ep_nguyen(n, "perm")
        return math.perm(n_) if k is None else math.perm(n_, _ep_nguyen(k, "perm"))

    def gcd(*a):
        return math.gcd(*[_ep_nguyen(v, "gcd") for v in a])

    def lcm(*a):
        return math.lcm(*[_ep_nguyen(v, "lcm") for v in a])

    M.update(comb=comb, perm=perm, gcd=gcd, lcm=lcm, isqrt=lambda v: math.isqrt(_ep_nguyen(v, "isqrt")),
             fib=fib, lucas=lucas, isprime=isprime, nextprime=nextprime, prevprime=prevprime,
             totient=totient, so_uoc=so_uoc, tong_uoc=tong_uoc, mobius=mobius,
             tong_chu_so=tong_chu_so, dao_so=dao_so, phan_hoach=so_phan_hoach,
             mod=lambda a, b: a % b, fmod=math.fmod)

    # ------------------------------------------------------------ góc
    M["degrees"] = lambda v: _chia(v * 180, ns_pi)
    M["radians"] = lambda v: _chia(v * ns_pi, 180)

    # ------------------------------------------------------------ giải tích số
    def _hh(f):
        if not callable(f):
            raise ValueError("tham số đầu phải là hàm (lambda t: ...)")
        return f

    def _vao_mp(v):
        return _sang_mp(v) if not isinstance(v, float) or not math.isinf(v) else (mp.inf if v > 0 else -mp.inf)

    def _ra_mp(v):
        if B == "mp":
            return v
        if B == "sym":
            return _sang_sy(_tu_mp(v)) if not isinstance(v, mp.mpc) else sy.sympify(v)
        return _tu_mp(v)

    def dao_ham(f, x0, n=1):
        _hh(f)
        n = _ep_nguyen(n, "dao_ham")
        if mp is not None:
            with mp.workdps(max(30, CFG.dps if B != "py" else 30)):
                return _ra_mp(mp.diff(f, _vao_mp(x0), n))
        h = 1e-5 * (1 + abs(float(x0)))
        if n != 1:
            raise ValueError("dao_ham bậc cao cần mpmath")
        return (f(float(x0) + h) - f(float(x0) - h)) / (2 * h)

    def tich_phan(f, a, b):
        _hh(f)
        if mp is not None:
            with mp.workdps(max(30, CFG.dps if B != "py" else 30)):
                return _ra_mp(mp.quad(f, [_vao_mp(a), _vao_mp(b)]))
        if sp_int is not None:
            return sp_int.quad(f, float(a), float(b))[0]
        a, b = float(a), float(b)
        n = 2000
        h = (b - a) / n
        s = f(a) + f(b)
        for k in range(1, n):
            s += (4 if k % 2 else 2) * f(a + k * h)
        return s * h / 3

    def gioi_han(f, x0, huong=0):
        _hh(f)
        if mp is None:
            raise ValueError("gioi_han cần mpmath")
        with mp.workdps(max(30, CFG.dps if B != "py" else 30)):
            x_ = _vao_mp(x0)
            if huong in (1, -1):
                return _ra_mp(mp.limit(f, x_, direction=huong))
            ph = mp.limit(f, x_, direction=1)
            tr = mp.limit(f, x_, direction=-1)
            if abs(ph - tr) > mp.mpf(10) ** (-10) * (1 + abs(ph)):
                raise ValueError("giới hạn trái ≠ giới hạn phải")
            return _ra_mp(ph)

    def sigma(f, a, b):
        _hh(f)
        ia, ib = _ep_nguyen(a, "sigma"), _ep_nguyen(b, "sigma")
        if ib - ia > 200_000:
            raise ValueError("sigma: quá nhiều số hạng (>200000)")
        s = 0
        for k in range(ia, ib + 1):
            s = s + f(k)
        return s

    def tich(f, a, b):
        _hh(f)
        ia, ib = _ep_nguyen(a, "tich"), _ep_nguyen(b, "tich")
        if ib - ia > 200_000:
            raise ValueError("tich: quá nhiều thừa số (>200000)")
        s = 1
        for k in range(ia, ib + 1):
            s = s * f(k)
        return s

    def tong_vo_han(f, a=1):
        _hh(f)
        if mp is None:
            raise ValueError("tong_vo_han cần mpmath")
        with mp.workdps(30 if B == "py" else CFG.dps):
            return _ra_mp(mp.nsum(f, [_vao_mp(a), mp.inf]))

    def lap(f, n, x0):
        n = _ep_nguyen(n, "lap")
        v = x0
        for _ in range(n):
            v = f(v)
        return v

    def nghiem_so(f, x0):
        if mp is None:
            raise ValueError("nghiem_so cần mpmath")
        with mp.workdps(30 if B == "py" else CFG.dps):
            return _ra_mp(mp.findroot(f, _vao_mp(x0)))

    M.update(dao_ham=dao_ham, tich_phan=tich_phan, gioi_han=gioi_han, sigma=sigma, tich=tich,
             tong_vo_han=tong_vo_han, lap=lap, nghiem_so=nghiem_so,
             diff=dao_ham, integral=tich_phan, limit=gioi_han)

    # ------------------------------------------------------------ đa trị
    def pm(v):
        return [v] if v == 0 else [v, -v]

    def cac_gia_tri(*v):
        return list(v)
    M.update(pm=pm, cac_gia_tri=cac_gia_tri)

    # ------------------------------------------------------------ thống kê / tiện ích
    def mean(*a):
        a = a[0] if len(a) == 1 and isinstance(a[0], (list, tuple, set)) else a
        return _chia(sum(a), len(a))
    M.update(mean=mean, fsum=lambda it: math.fsum(it), prod=math.prod,
             median=statistics.median, stdev=statistics.stdev, variance=statistics.variance)

    # ------------------------------------------------------------ built-ins an toàn
    bi = dict(abs=abs, min=min, max=max, sum=sum, round=round, len=len, range=range, sorted=sorted,
              any=any, all=all, enumerate=enumerate, zip=zip, map=map, filter=filter, tuple=tuple,
              list=list, set=set, dict=dict, int=int, float=float, complex=complex, bool=bool,
              divmod=divmod, pow=lambda a, b, m=None: (pow(a, b, m) if m is not None else _luythua(a, b)),
              reversed=reversed, isinstance=isinstance, str=str, print=print)

    ns.update(M)
    ns.update(_luythua=_luythua, _chia=_chia, Fraction=Fraction, Decimal=Decimal,
              math=math, cmath=cmath, statistics=statistics, itertools=itertools,
              functools=functools, operator=operator, fractions=fractions, decimal=decimal)
    if np is not None:
        ns["np"] = np
        ns["numpy"] = np
    if sp_special is not None:
        ns["sp"] = sp_special
    if mp is not None:
        ns["mp"] = mp
        ns["mpmath"] = mp
    if sy is not None:
        ns["sy"] = sy
        ns["sympy"] = sy
    for ten, goc in _ALIAS_TEN.items():
        if goc in ns and ten not in ns:
            ns[ten] = ns[goc]
    ns["__builtins__"] = bi
    # tên người dùng thường dùng: ln/log đã có ; 'e' là hằng số Euler
    return ns


def _boc_mp_sang_sy(ten, f_mp):
    def ham(*a):
        return _sang_sy(_tu_mp(f_mp(*[_sang_mp(v) for v in a])))
    ham.__name__ = ten
    return ham


def _frac_don_gian(v, max_mau=1000):
    """Số thực (float/mpf) -> Fraction đơn giản nếu gần đúng một phân số mẫu nhỏ."""
    try:
        f = float(v)
    except (TypeError, ValueError, OverflowError):
        return None
    if f != f or math.isinf(f):
        return None
    fr = Fraction(f).limit_denominator(max_mau)
    if abs(float(fr) - f) <= 1e-12 * max(1.0, abs(f)):
        return fr
    return None


def _mu_phuc_cuc(a, p, q):
    """(a)^(p/q) với a<0 hữu tỉ, nhánh chính, loại nhiễu số học."""
    if q == 2:
        r = cmath.sqrt(a)
        return r ** p if p != 1 else r
    return _mu_phuc_float(float(a), p / q)


def _mu_phuc_float(a, b):
    """a^b với a<0 thực, b thực không nguyên (nhánh chính), cắt nhiễu < 1e-15."""
    r = (-a) ** b
    th = math.pi * b
    re_, im_ = r * math.cos(th), r * math.sin(th)
    if abs(re_) < 1e-15 * r:
        re_ = 0.0
    if abs(im_) < 1e-15 * r:
        im_ = 0.0
    return complex(re_, im_)


# ===========================================================================
#  7. ĐỐI TƯỢNG BIỂU THỨC
# ===========================================================================
class BieuThuc:
    """Biên dịch một phương trình (chuỗi hoặc hàm Python) và gọi tại một điểm."""

    def __init__(self, nguon, ten="", backend=None, che_do=None, chi_hang=False):
        self.nguon = nguon
        self.ten = ten
        self.ctx = NgCanh(backend, che_do)
        self.kieu = "ham"            # ham | phuong_trinh | python
        self.bien = "x"
        self.vt = self.vp = None
        self.van_ban_py = ""
        self.chi_hang = chi_hang
        self._cache_sym = "chua"
        self.ns = xay_ns(self.ctx)
        if callable(nguon):
            self.kieu = "python"
            self.f = nguon
            self.van_ban_py = "<hàm Python %s>" % getattr(nguon, "__name__", "?")
        else:
            self._bien_dich(str(nguon))

    # ---------------------------------------------------------------
    def _bien_dich(self, src):
        s, kieu, vt, vp = tien_xu_ly(src)
        self.kieu, self.vt, self.vp, self.van_ban_py = kieu, vt, vp, s
        try:
            cay = ast.parse(s, mode="eval")
        except SyntaxError as ex:
            raise LoiBieuThuc("lỗi cú pháp: %s\n   biểu thức sau chuẩn hóa: %s" % (ex.msg, s))
        _kiem_tra_ast(cay)
        tu_do = _ten_tu_do(cay.body)
        chua = [n for n in tu_do if n not in self.ns and n not in self.ns["__builtins__"] and n != "x"]
        if "x" in tu_do:
            if chua:
                raise LoiBieuThuc(self._thong_bao_ten(chua))
            bien = "x"
        elif len(chua) == 1 and not chua[0].startswith("_"):
            bien = chua[0]
        elif chua:
            raise LoiBieuThuc(self._thong_bao_ten(chua))
        else:
            bien = "x"
        self.bien = bien
        bd = _BienDoi(self.ctx)
        thân = bd.visit(cay.body)
        self.ns.update(bd.hang)
        lam_da = ast.Lambda(
            args=ast.arguments(posonlyargs=[], args=[ast.arg(arg=bien)], vararg=None, kwonlyargs=[],
                               kw_defaults=[], kwarg=None, defaults=[]),
            body=thân)
        goi = ast.Expression(body=lam_da)
        ast.fix_missing_locations(goi)
        try:
            ma = compile(goi, "<phuong_trinh>", "eval")
            self.f = eval(ma, self.ns)           # noqa: S307  (namespace đã khóa)
        except Exception as ex:
            raise LoiBieuThuc("không biên dịch được: %s" % ex)

    def _thong_bao_ten(self, chua):
        goi_y = []
        for n in chua:
            g = difflib.get_close_matches(n, [k for k in list(self.ns) + list(self.ns["__builtins__"]) if not k.startswith("_")], n=2, cutoff=0.6)
            goi_y.append("'%s'%s" % (n, " (ý bạn là %s?)" % " / ".join(g) if g else ""))
        return ("tên chưa định nghĩa: %s. Biến phải là x; gõ  help ham  để xem hàm có sẵn." % ", ".join(goi_y))

    # ---------------------------------------------------------------
    def chuyen_x(self, x):
        """Đổi x (int/Fraction/float/±inf) sang kiểu của backend."""
        B = self.ctx.backend
        if B == "py":
            return x
        if B == "mp":
            if isinstance(x, int):
                return x
            if isinstance(x, Fraction):
                return mp.mpf(x.numerator) / x.denominator
            if isinstance(x, float):
                return mp.inf if x == INF else (-mp.inf if x == -INF else mp.mpf(x))
            return x
        return _sang_sy(x)

    def goi(self, x):
        """Gọi hàm tại x (đã đúng kiểu backend). Có thể trả list nếu đa trị."""
        return self.f(x)

    def tinh(self, x):
        return self.f(self.chuyen_x(x))

    # ---------------------------------------------------------------
    def mo_ta(self):
        if self.kieu == "python":
            return self.van_ban_py
        if self.kieu == "phuong_trinh":
            return "F(%s) = (%s) - (%s)      [khảo sát nghiệm của  %s = %s]" % (
                self.bien, self.vt, self.vp, self.vt, self.vp)
        return "f(%s) = %s" % (self.bien, str(self.nguon).strip())

    # ---------------------------------------------------------------
    def ham_float(self, che_do="thuc", nhanh=0):
        """Hàm f(float) -> float (NaN nếu lỗi / phức) dùng cho tối ưu, tìm nghiệm."""
        bt = BieuThuc(self.nguon, backend="py", che_do=che_do)
        f = bt.f

        def g(x):
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    r = f(float(x))
                if isinstance(r, (list, tuple, set)):
                    r = list(r)[nhanh]
                if isinstance(r, complex):
                    return r.real if r.imag == 0 else NAN
                if _la_mp(r):
                    r = _tu_mp(r)
                    if not isinstance(r, (int, float, Fraction)):
                        return NAN
                return float(r)
            except Exception:
                return NAN
        return g

    def ham_phuc(self, nhanh=0):
        """Hàm f(complex) -> complex (NaN nếu lỗi)."""
        bt = BieuThuc(self.nguon, backend="py", che_do="phuc")
        f = bt.f

        def g(z):
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    r = f(complex(z))
                if isinstance(r, (list, tuple, set)):
                    r = list(r)[nhanh]
                if _la_mp(r):
                    r = _tu_mp(r)
                return complex(r)
            except Exception:
                return complex(NAN, NAN)
        return g

    def ham_mp(self, che_do="phuc"):
        """Hàm đánh giá mpmath độ chính xác cao (None nếu thiếu mpmath)."""
        if mp is None:
            return None
        try:
            bt = BieuThuc(self.nguon, backend="mp", che_do=che_do)
        except LoiBieuThuc:
            return None
        return bt.f

    def bieu_thuc_sympy(self):
        """(biểu_thức_sympy, ký_hiệu) hoặc None nếu không chuyển được (tùy khúc, hàm Python...)."""
        if self._cache_sym != "chua":
            return self._cache_sym
        kq = None
        if sy is not None and self.kieu != "python":
            try:
                bt = BieuThuc(self.nguon, backend="sym", che_do="tu_dong")
                X = sy.Symbol(bt.bien)
                e = bt.f(X)
                if not isinstance(e, (list, tuple, set)) and isinstance(sy.sympify(e), sy.Expr):
                    kq = (sy.sympify(e), X)
            except Exception:
                kq = None
        self._cache_sym = kq
        return kq


def chay_co_thoi_gian(fn, giay=None):
    """Chạy fn() trong luồng nền, quá giờ trả về (False, None)."""
    giay = giay or CFG.thoi_gian_sympy
    kq = {}

    def lam():
        try:
            kq["v"] = fn()
            kq["ok"] = True
        except BaseException as ex:  # noqa
            kq["loi"] = ex
    t = threading.Thread(target=lam, daemon=True)
    t.start()
    t.join(giay)
    if t.is_alive():
        return False, "quá thời gian %.0fs" % giay
    if "loi" in kq:
        return False, str(kq["loi"])[:100]
    return True, kq.get("v")


# ===========================================================================
#  8. KẾT QUẢ MỘT ĐIỂM + PHÂN LOẠI KIỂU SỐ
# ===========================================================================
_GIOI_HAN_MU_BIT = 4000


def _frac_tu_mpf(m):
    """mpf -> Fraction chính xác; nếu cỡ > 2^4000 thì kẹp lại (thứ tự so sánh vẫn đúng, hiển thị dùng mpf gốc)."""
    sign, man, exp, bc = m._mpf_
    man = int(man)
    if man and exp + bc > _GIOI_HAN_MU_BIT:
        v = Fraction(2) ** _GIOI_HAN_MU_BIT
    elif man and exp + bc < -_GIOI_HAN_MU_BIT:
        v = Fraction(1, 2 ** _GIOI_HAN_MU_BIT)
    elif exp >= 0:
        v = Fraction(man * (1 << exp))
    else:
        v = Fraction(man, 1 << (-exp))
    return -v if sign else v


def _frac_tu_tuple(t):
    sign, man, exp, bc = t
    man = int(man)
    v = Fraction(man * (1 << exp)) if exp >= 0 else Fraction(man, 1 << (-exp))
    return -v if sign else v


def _float_an_toan(F):
    try:
        return float(F)
    except OverflowError:
        return INF if F > 0 else -INF


class KetQua:
    """Một dòng kết quả: x, giá trị, kiểu số, tồn tại ∃/∄ ..."""

    __slots__ = ("stt", "x", "loai_diem", "nhanh", "raw", "kind", "Fre", "Fim", "re", "im",
                 "chinh_xac", "xap_xi", "irr", "loi", "loi_loai", "py_type", "ghi_chu",
                 "_tags", "_bd", "sym_txt", "x_vc")

    def __init__(self, x, loai_diem="lưới", nhanh=0):
        self.stt = 0
        self.x = x
        self.loai_diem = loai_diem
        self.nhanh = nhanh
        self.raw = None
        self.kind = "err"
        self.Fre = self.Fim = None
        self.re = self.im = NAN
        self.chinh_xac = False
        self.xap_xi = False
        self.irr = None
        self.loi = ""
        self.loi_loai = ""
        self.py_type = ""
        self.ghi_chu = ""
        self._tags = None
        self._bd = None
        self.sym_txt = None
        self.x_vc = False

    # ------------------------------------------------------------ tạo
    @staticmethod
    def tu_loi(x, ex, loai_diem="lưới", nhanh=0):
        kq = KetQua(x, loai_diem, nhanh)
        kq.kind = "err"
        kq.loi, kq.loi_loai = mo_ta_loi(ex)
        kq.py_type = type(ex).__name__
        return kq

    @staticmethod
    def tu_gia_tri(x, raw, ctx, loai_diem="lưới", nhanh=0):
        kq = KetQua(x, loai_diem, nhanh)
        try:
            kq._nap(raw, ctx)
        except Exception as ex:  # noqa
            kq.kind = "err"
            kq.loi, kq.loi_loai = mo_ta_loi(ex)
        return kq

    # ------------------------------------------------------------ nạp & phân loại
    def _nap(self, raw, ctx):
        self.raw = raw
        self.py_type = type(raw).__name__
        if np is not None and isinstance(raw, np.generic):
            raw = raw.item()
        if isinstance(raw, bool):
            raw = int(raw)
        rat_exact, sym_exact = False, False
        tol = Fraction(CFG.dung_sai).limit_denominator(10 ** 30) if CFG.dung_sai > 0 else Fraction(0)
        Fre = Fim = None
        irr = None

        if raw is None:
            raise ValueError("hàm không trả về giá trị (None)")
        if isinstance(raw, int):
            Fre, Fim, rat_exact = Fraction(raw), Fraction(0), True
        elif isinstance(raw, Fraction):
            Fre, Fim, rat_exact = raw, Fraction(0), True
        elif isinstance(raw, Decimal):
            if raw.is_nan():
                return self._dac_biet("nan")
            if raw.is_infinite():
                return self._dac_biet("pinf" if raw > 0 else "ninf")
            Fre, Fim, rat_exact = Fraction(raw), Fraction(0), True
        elif isinstance(raw, float):
            if raw != raw:
                return self._dac_biet("nan")
            if math.isinf(raw):
                return self._dac_biet("pinf" if raw > 0 else "ninf")
            Fre, Fim = Fraction(raw), Fraction(0)
        elif isinstance(raw, complex):
            if raw.real != raw.real or raw.imag != raw.imag:
                return self._dac_biet("nan")
            if math.isinf(raw.real) or math.isinf(raw.imag):
                if raw.imag == 0:
                    return self._dac_biet("pinf" if raw.real > 0 else "ninf")
                return self._dac_biet("cinf")
            Fre, Fim = Fraction(raw.real), Fraction(raw.imag)
        elif _la_mp(raw):
            tol = Fraction(10) ** (-(CFG.dps * 3 // 5)) if ctx.backend != "py" else tol
            if isinstance(raw, mp.mpc):
                r_, i_ = raw.real, raw.imag
            else:
                r_, i_ = raw, mp.mpf(0)
            if mp.isnan(r_) or mp.isnan(i_):
                return self._dac_biet("nan")
            if mp.isinf(r_) or mp.isinf(i_):
                if i_ == 0:
                    return self._dac_biet("pinf" if r_ > 0 else "ninf")
                return self._dac_biet("cinf")
            Fre, Fim = _frac_tu_mpf(r_), _frac_tu_mpf(i_)
        elif _la_sy(raw):
            return self._nap_sympy(raw, ctx)
        else:
            raise TypeError("kiểu trả về không phải số: %s" % type(raw).__name__)

        # chế độ chỉ số thực + kết quả phức
        self._phan_loai(Fre, Fim, rat_exact, sym_exact, tol, irr, ctx)

    def _nap_sympy(self, raw, ctx):
        if raw is sy.nan or raw == sy.nan:
            return self._dac_biet("nan")
        if raw == sy.zoo:
            return self._dac_biet("cinf")
        if raw == sy.oo:
            return self._dac_biet("pinf")
        if raw == -sy.oo:
            return self._dac_biet("ninf")
        if raw.has(sy.nan):
            return self._dac_biet("nan")
        if raw.has(sy.zoo):
            return self._dac_biet("cinf")
        if raw.has(sy.oo) or raw.has(-sy.oo):
            return self._dac_biet("pinf")
        self.chinh_xac = True
        if raw.is_Integer:
            return self._phan_loai(Fraction(int(raw)), Fraction(0), True, True, Fraction(0), None, ctx)
        if raw.is_Rational:
            return self._phan_loai(Fraction(int(raw.p), int(raw.q)), Fraction(0), True, True, Fraction(0), None, ctx)
        if not raw.is_number:
            raise ValueError("kết quả còn chứa biến / ký hiệu: %s" % raw)
        val = sy.N(raw, max(20, CFG.dps))
        re_, im_ = val.as_real_imag()
        if not (re_.is_Float or re_.is_Integer or re_.is_Rational) or not (im_.is_Float or im_.is_Integer or im_.is_Rational):
            raise ValueError("không tính được giá trị số của %s" % raw)

        def tp(v):
            if v.is_Float:
                return _frac_tu_tuple(v._mpf_) if v != 0 else Fraction(0)
            return Fraction(int(v.p), int(v.q)) if v.is_Rational else Fraction(0)
        Fre, Fim = tp(re_), tp(im_)
        # số phức chính xác: có phần ảo khác 0 thật sự?
        if raw.is_real is True:
            Fim = Fraction(0)
        elif raw.is_real is False and Fim == 0:
            Fim = Fraction(10) ** (-CFG.dps)
        irr = True if raw.is_irrational else None
        txt = str(raw)
        self.sym_txt = txt if len(txt) <= 60 else None
        self._phan_loai(Fre, Fim, False, True, Fraction(0), irr, ctx)

    def _dac_biet(self, loai):
        self.kind = loai
        self.re = {"pinf": INF, "ninf": -INF}.get(loai, NAN)
        self.im = 0.0 if loai in ("pinf", "ninf") else NAN
        return None

    @staticmethod
    def _kind_thuc(F, rat_exact, sym_exact, tol):
        """(kind, F_chuẩn, xấp_xỉ) cho một số thực dưới dạng Fraction."""
        if F.denominator == 1:
            return "int", F, False
        if rat_exact:
            return "frac", F, False
        if sym_exact:
            return "real", F, False
        eps = tol * max(1, abs(F))
        n = round(F)
        if abs(F - n) <= eps:
            return "int", Fraction(n), True
        q = F.limit_denominator(CFG.max_mau)
        if abs(F - q) <= eps:
            return "frac", q, (F != q)
        return "real", F, False

    def _phan_loai(self, Fre, Fim, rat_exact, sym_exact, tol, irr, ctx):
        self.chinh_xac = rat_exact or sym_exact
        eps_im = tol * max(1, abs(Fre))
        coi_la_thuc = (Fim == 0) or (not (rat_exact or sym_exact) and abs(Fim) <= eps_im)
        xap_xi = False
        if coi_la_thuc:
            if Fim != 0:
                xap_xi = True
            k, F, ax = self._kind_thuc(Fre, rat_exact, sym_exact, tol)
            self.kind, self.Fre, self.Fim = k, F, Fraction(0)
            self.xap_xi = xap_xi or ax
            if k == "real":
                self.irr = True if irr else (None if not sym_exact else irr)
            self.re = _float_an_toan(F)
            self.im = 0.0
            return
        # --- phức thật sự ---
        if ctx.che_do == "thuc":
            raise ValueError("kết quả là số phức (chế độ 'thuc' chỉ chấp nhận số thực)")
        eps_re = tol * max(1, abs(Fim))
        if not (rat_exact or sym_exact) and abs(Fre) <= eps_re:
            Fre_c, ax1, kr = Fraction(0), Fre != 0, "int"
        else:
            kr, Fre_c, ax1 = self._kind_thuc(Fre, rat_exact, sym_exact, tol)
        ki, Fim_c, ax2 = self._kind_thuc(Fim, rat_exact, sym_exact, tol)
        self.kind = "complex"
        self.Fre, self.Fim = Fre_c, Fim_c
        self.xap_xi = ax1 or ax2
        self.re, self.im = _float_an_toan(Fre_c), _float_an_toan(Fim_c)
        self.irr = True if ((irr or sym_exact) and not rat_exact) else None
        self.ghi_chu = ""

    # ------------------------------------------------------------ truy vấn
    @property
    def ton_tai(self):
        if self.kind in ("err", "nan"):
            return "∄"
        if self.kind in ("pinf", "ninf", "cinf"):
            return "∃∞"
        return "∃"

    @property
    def la_thuc(self):
        return self.kind in ("int", "frac", "real")

    @property
    def huu_han(self):
        return self.kind in ("int", "frac", "real", "complex")

    def gia_tri_py(self):
        """Giá trị Python để so sánh (int/Fraction/float/complex/nan/inf)."""
        k = self.kind
        if k == "int":
            return int(self.Fre)
        if k == "frac":
            return self.Fre
        if k == "real":
            return self.re
        if k == "complex":
            return complex(self.re, self.im)
        if k == "pinf":
            return INF
        if k == "ninf":
            return -INF
        return NAN

    def modul(self):
        if self.kind == "complex":
            return math.hypot(self.re, self.im)
        if self.la_thuc:
            return abs(self.re)
        return INF if self.kind in ("pinf", "ninf", "cinf") else NAN

    def goc(self):
        if self.kind == "complex":
            return math.atan2(self.im, self.re)
        if self.la_thuc:
            return 0.0 if self.re >= 0 else math.pi
        return NAN

    # ------------------------------------------------------------ nhãn kiểu
    def ten_kieu(self):
        k = self.kind
        if k == "err":
            return "ERR"
        if k == "nan":
            return "NaN"
        if k == "pinf":
            return "+∞"
        if k == "ninf":
            return "-∞"
        if k == "cinf":
            return "∞ phức"
        ax = "≈" if self.xap_xi else ""
        if k == "int":
            n = self.Fre
            if n == 0:
                return ax + "số 0"
            return ax + ("nguyên dương" if n > 0 else "nguyên âm")
        if k == "frac":
            return ax + ("phân số dương" if self.Fre > 0 else "phân số âm")
        if k == "real":
            if self.irr is True:
                return "vô tỉ"
            return "vô tỉ?" if not self.chinh_xac else "thực (vô tỉ?)"
        # complex
        re0 = self.Fre == 0
        if re0:
            return ax + "thuần ảo"
        if self.Fre.denominator == 1 and self.Fim.denominator == 1:
            return ax + "phức Gauss"
        if self.Fre.denominator != 1 or self.Fim.denominator != 1:
            ra = self._huu_ti_dn(self.Fre) and self._huu_ti_dn(self.Fim)
            if ra:
                return ax + "phức hữu tỉ"
        return ax + "phức"

    def _huu_ti_dn(self, F):
        if F.denominator == 1:
            return True
        if self.irr is True:
            return False
        return self.chinh_xac or F.limit_denominator(CFG.max_mau) == F

    # ------------------------------------------------------------ hiển thị giá trị
    def bd(self):
        if self._bd is None:
            self._bd = self._tao_bd()
        return self._bd

    def _so_hien_thi(self, F, goc=None, la_float=False):
        """Hiển thị một phần số thực (Fraction F)."""
        n = CFG.so_chu_so
        if F.denominator == 1:
            return dinh_dang_so_lon(int(F))
        if goc is not None and _la_mp(goc):
            return mp.nstr(goc, n)
        f = _float_an_toan(F)
        if math.isinf(f) or f == 0.0 and F != 0:
            q = Decimal(F.numerator) / Decimal(F.denominator)
            return "%.*e" % (n - 1, q) if False else format(q, ".%dg" % n)
        return dinh_dang_float(f)

    def _tao_bd(self):
        k = self.kind
        if k == "err":
            return "ERR: " + self.loi
        if k == "nan":
            return "NaN"
        if k == "pinf":
            return "+∞"
        if k == "ninf":
            return "-∞"
        if k == "cinf":
            return "∞ phức"
        ax = "≈" if self.xap_xi else ""
        raw = self.raw
        if k == "int":
            return ax + dinh_dang_so_lon(int(self.Fre))
        if k == "frac":
            F = self.Fre
            if abs(F.numerator).bit_length() > 120 or F.denominator.bit_length() > 120:
                return ax + self._so_hien_thi(F, raw)
            f = _float_an_toan(F)
            return "%s%d/%d ≈ %s" % (ax, F.numerator, F.denominator, dinh_dang_float(f, 10))
        if k == "real":
            if self.sym_txt and self.sym_txt not in (self._so_hien_thi(self.Fre),):
                return "%s ≈ %s" % (self.sym_txt, self._so_hien_thi(self.Fre, raw))
            return self._so_hien_thi(self.Fre, raw)
        # complex
        if _la_mp(raw) and isinstance(raw, mp.mpc):
            a, b = self._so_hien_thi(self.Fre, raw.real), self._so_hien_thi(self.Fim, raw.imag)
        else:
            a, b = self._so_hien_thi(self.Fre), self._so_hien_thi(self.Fim)
        if self.Fre == 0:
            txt = ("%si" % ("" if b == "1" else "-" if b == "-1" else b))
        else:
            dau = "-" if self.Fim < 0 else "+"
            bb = b[1:] if b.startswith("-") else b
            txt = "%s %s %si" % (a, dau, "" if bb == "1" else bb)
        if self.sym_txt:
            txt = "%s ≈ %s" % (self.sym_txt, txt)
        return ax + txt

    def x_txt(self):
        return dinh_dang_x(self.x)


def mo_ta_loi(ex):
    """Chuyển exception thành (thông_điệp_tiếng_Việt, loại)."""
    ten = type(ex).__name__
    msg = str(ex).strip()
    if isinstance(ex, ZeroDivisionError):
        return ("chia cho 0" if not msg or "division" in msg or "zero" in msg.lower() else msg), "div0"
    if isinstance(ex, OverflowError):
        return "tràn số (%s)" % (msg[:50] or "kết quả quá lớn"), "overflow"
    if isinstance(ex, ValueError):
        low = msg.lower()
        if "domain" in low or "math domain" in low:
            return "ngoài miền xác định", "domain"
        if "pole" in low or "cực điểm" in low:
            return "cực điểm (hàm không xác định)", "pole"
        return msg[:90] or "giá trị không hợp lệ", "domain"
    if isinstance(ex, TypeError):
        if "not supported between" in msg or "'<'" in msg or "'>'" in msg:
            return "không so sánh được (số phức hoặc kiểu khác)", "type"
        if "complex" in msg and ("can't convert" in msg or "must be real" in msg):
            return "cần số thực nhưng nhận số phức", "type"
        return "kiểu dữ liệu: " + msg[:80], "type"
    if isinstance(ex, RecursionError):
        return "đệ quy quá sâu", "other"
    if isinstance(ex, MemoryError):
        return "hết bộ nhớ", "other"
    if isinstance(ex, (ArithmeticError,)):
        return msg[:90] or ten, "other"
    return ("%s: %s" % (ten, msg[:80])) if msg else ten, "other"


# ===========================================================================
#  9. GIỚI HẠN TẠI ±∞  (sympy -> số học chính xác cao -> trực tiếp)
# ===========================================================================
class LoiGioiHan(Exception):
    pass


def _ve_complex(v):
    if _la_mp(v):
        try:
            return complex(v)
        except (OverflowError, ValueError):
            return complex(INF, 0) if (isinstance(v, mp.mpf) and v > 0) else complex(-INF, 0)
    return complex(v)


def uoc_luong_gioi_han_so(bt, dau, ks=(4, 6, 9, 12, 15, 18, 24)):
    """
    Ước lượng lim_{x->dau*∞} f(x) bằng số học mpmath (hoặc float).
    Trả về giá trị (float/complex/±inf) hoặc ném LoiGioiHan.
    """
    f_mp = bt.ham_mp("phuc") if mp is not None else None
    gia_tri = []
    for k in ks:
        try:
            if f_mp is not None:
                with mp.workdps(60):
                    xv = mp.mpf(10) ** k * dau
                    r = f_mp(xv)
                    if isinstance(r, (list, tuple, set)):
                        r = list(r)[0]
                    c = _ve_complex(_sang_mp(r))
            else:
                r = bt.ham_phuc()(complex(dau * 10.0 ** k, 0))
                c = r
            if c != c:
                continue
            gia_tri.append(c)
        except Exception:
            continue
    if len(gia_tri) < 4:
        raise LoiGioiHan("không đủ điểm hợp lệ để ước lượng giới hạn")
    mod = [abs(v) for v in gia_tri]
    # hội tụ?
    cuoi = gia_tri[-3:]
    sai = max(abs(cuoi[0] - cuoi[1]), abs(cuoi[1] - cuoi[2]))
    tham_chieu = 1 + abs(cuoi[2])
    gach_giua = abs(gia_tri[-4] - gia_tri[-3]) if len(gia_tri) >= 4 else INF
    if all(not math.isinf(m) for m in mod[-3:]) and sai <= 1e-9 * tham_chieu and sai <= gach_giua + 1e-300:
        v = cuoi[2]
        return v.real if abs(v.imag) <= 1e-12 * max(1, abs(v.real)) else v
    # phân kỳ ra vô cực?
    tang = all(mod[i] > mod[i - 1] * 1.5 for i in range(len(mod) - 3, len(mod))) or mod[-1] == INF
    if tang and mod[-1] > 1e6:
        v = gia_tri[-1]
        if abs(v.imag) <= 1e-9 * abs(v.real):
            return INF if v.real > 0 else -INF
        raise LoiGioiHan("tiến ra ∞ theo hướng phức (modul → ∞)")
    raise LoiGioiHan("không có giới hạn (dao động hoặc không hội tụ)")


def gioi_han_vo_cuc(bt, dau):
    """
    Giới hạn tại dau*∞ (dau = +1 / -1).
    Trả về (giá_trị_raw, nguồn, ghi_chú). Ném LoiGioiHan nếu không tồn tại.
    """
    that_bai = []
    # --- 1. sympy chính xác ---
    if sy is not None:
        bs = bt.bieu_thuc_sympy()
        if bs is not None:
            e, X = bs
            try:
                ok, v = chay_co_thoi_gian(lambda: sy.limit(e, X, sy.oo if dau > 0 else -sy.oo))
            except Exception as ex:  # noqa
                ok, v = False, str(ex)
            if ok and v is not None and not (isinstance(v, sy.Basic) and (v.has(sy.Limit) or v.has(sy.AccumBounds) or v.has(sy.nan))):
                return v, "sympy", "giới hạn chính xác (sympy)"
            that_bai.append("sympy: %s" % (v if not ok else "không rút gọn được"))
    # --- 2. số học chính xác cao ---
    try:
        v = uoc_luong_gioi_han_so(bt, dau)
        return v, "so", "giới hạn ước lượng số học (độ chính xác cao)"
    except LoiGioiHan as ex:
        that_bai.append(str(ex))
        if "dao động" in str(ex) or "phức" in str(ex):
            raise
    except Exception as ex:  # noqa
        that_bai.append(str(ex))
    raise LoiGioiHan("; ".join(that_bai)[:100] or "không xác định")


# ===========================================================================
#  10. DANH SÁCH KẾT QUẢ + CHẠY LƯỚI
# ===========================================================================
class DanhSach:
    """Toàn bộ kết quả của một lần chạy."""

    def __init__(self, bt, mien):
        self.bt = bt
        self.mien = mien
        self.rows = []
        self.thoi_gian = 0.0
        self.bi_ngat = False

    def __len__(self):
        return len(self.rows)

    def danh_so(self):
        for i, r in enumerate(self.rows, 1):
            r.stt = i


def _xuat_ket_qua(bt, x, raw, loai, rows):
    """Thêm 1 hoặc nhiều KetQua (đa trị) vào rows."""
    if isinstance(raw, (list, tuple, set, frozenset)):
        vals = list(raw)
        if not vals:
            rows.append(KetQua.tu_loi(x, ValueError("hàm trả về danh sách rỗng"), loai))
            return
        for j, v in enumerate(vals):
            kq = KetQua.tu_gia_tri(x, v, bt.ctx, loai, j)
            rows.append(kq)
    else:
        rows.append(KetQua.tu_gia_tri(x, raw, bt.ctx, loai, 0))


def chay(bt, mien, tien_do=True):
    """Tính phương trình trên toàn bộ lưới. Trả về DanhSach."""
    diem = mien.sinh()
    ds = DanhSach(bt, mien)
    rows = ds.rows
    t0 = time.time()
    n = len(diem)
    hien_tien_do = tien_do and n >= 20000 and sys.stderr.isatty()
    ctx_mp = mp.workdps(CFG.dps) if (mp is not None and bt.ctx.backend in ("mp", "sym")) else contextlib.nullcontext()
    try:
        with warnings.catch_warnings(), ctx_mp:
            warnings.simplefilter("ignore")
            cache_vc = {}
            for i, d in enumerate(diem):
                x = d.x
                if hien_tien_do and i % 5000 == 0:
                    sys.stderr.write("\r  đang tính %d/%d (%.0f%%) " % (i, n, 100.0 * i / n))
                    sys.stderr.flush()
                if isinstance(x, float) and math.isinf(x):
                    _tinh_vo_cuc(bt, x, d.loai, rows, cache_vc)
                    continue
                try:
                    raw = bt.f(bt.chuyen_x(x)) if not bt.chi_hang else bt.f(None)
                except KeyboardInterrupt:
                    raise
                except Exception as ex:  # noqa
                    rows.append(KetQua.tu_loi(x, ex, d.loai))
                    continue
                _xuat_ket_qua(bt, x, raw, d.loai, rows)
    except KeyboardInterrupt:
        ds.bi_ngat = True
    if hien_tien_do:
        sys.stderr.write("\r" + " " * 60 + "\r")
    ds.thoi_gian = time.time() - t0
    ds.danh_so()
    return ds


def _tinh_vo_cuc(bt, x, loai, rows, cache):
    dau = 1 if x > 0 else -1
    try:
        v, nguon, ghi = gioi_han_vo_cuc(bt, dau)
        kq_list = []
        _xuat_ket_qua(bt, x, v, loai, kq_list)
        for kq in kq_list:
            kq.ghi_chu = ghi
            kq.x_vc = True
        rows.extend(kq_list)
        return
    except LoiGioiHan as ex:
        loi_gh = str(ex)
    except Exception as ex:  # noqa
        loi_gh = str(ex)
    # dự phòng: đánh giá trực tiếp tại ±inf
    try:
        raw = bt.f(bt.chuyen_x(x))
        tmp = []
        _xuat_ket_qua(bt, x, raw, loai, tmp)
        ok = [k for k in tmp if k.kind not in ("err", "nan")]
        if ok:
            for k in ok:
                k.ghi_chu = "đánh giá trực tiếp tại ∞ (không xác minh được giới hạn)"
                k.x_vc = True
            rows.extend(ok)
            return
    except Exception:  # noqa
        pass
    kq = KetQua(x, loai)
    kq.kind = "err"
    kq.loi = "không có giới hạn: " + loi_gh[:70]
    kq.loi_loai = "limit"
    kq.x_vc = True
    rows.append(kq)


# ===========================================================================
#  11. NHÃN KIỂU SỐ (tags) — nền tảng của bộ lọc
# ===========================================================================
# tên chuẩn -> (mô tả, [bí danh])
BANG_NHAN = collections.OrderedDict([
    # --- tồn tại ---
    ("ton_tai",      ("∃  giá trị hữu hạn tồn tại (thực hoặc phức)", ["exists", "ex", "ton", "co"])),
    ("ton_tai_vc",   ("∃∞ tồn tại trong tập mở rộng (±∞)", ["exists_inf", "ex_inf"])),
    ("khong_ton_tai", ("∄  không tồn tại (ERR hoặc NaN)", ["not_exists", "nexists", "ko_ton_tai", "notex"])),
    ("huu_han",      ("số hữu hạn (không ERR/NaN/∞)", ["finite", "hh"])),
    ("loi",          ("ERR: tính bị lỗi (chia 0, ngoài miền, tràn số ...)", ["err", "error", "ERR"])),
    ("nan",          ("NaN (không phải số)", ["NaN", "isnan"])),
    ("vc",           ("vô cực (±∞ hoặc ∞ phức)", ["inf", "infinity", "vo_cuc", "oo"])),
    ("vc_duong",     ("+∞", ["pinf", "+oo", "inf_duong"])),
    ("vc_am",        ("-∞", ["ninf", "-oo", "inf_am"])),
    ("vc_phuc",      ("∞ phức (không hướng)", ["cinf", "zoo", "complex_inf"])),
    # --- tập số ---
    ("thuc",         ("số thực hữu hạn (ℝ)", ["real", "R", "so_thuc"])),
    ("phuc",         ("số phức THẬT SỰ (phần ảo ≠ 0)", ["complex", "C", "non_real", "so_phuc"])),
    ("moi_phuc",     ("mọi số hữu hạn xét trong ℂ (thực lẫn phức)", ["any_complex", "all_complex", "trong_C"])),
    ("ao",           ("thuần ảo: Re = 0, Im ≠ 0", ["imag", "pure_imag", "thuan_ao"])),
    ("gauss",        ("số nguyên Gauss a+bi (a,b nguyên, b≠0)", ["gaussian", "gauss_int"])),
    ("phuc_huu_ti",  ("phức có Re, Im đều hữu tỉ, Im ≠ 0", ["complex_rational", "phuc_q"])),
    ("don_vi",       ("|z| = 1 (trên đường tròn đơn vị)", ["unit", "unit_modulus"])),
    ("nguyen",       ("số nguyên (ℤ)", ["int", "integer", "Z"])),
    ("tu_nhien",     ("số tự nhiên n ≥ 0 (ℕ, gồm 0)", ["nat", "natural", "N"])),
    ("nguyen_duong", ("số nguyên dương (ℕ*)", ["nat1", "posint", "Z_plus", "N_star"])),
    ("nguyen_am",    ("số nguyên âm", ["negint", "Z_minus"])),
    ("huu_ti",       ("số hữu tỉ (ℚ, gồm cả nguyên)", ["rational", "Q"])),
    ("phan_so",      ("hữu tỉ không nguyên (phân số)", ["fraction", "frac", "fr"])),
    ("vo_ti",        ("vô tỉ (chắc chắn hoặc rất có thể)", ["irrational", "I"])),
    ("vo_ti_chac",   ("vô tỉ đã chứng minh (backend sym)", ["irrational_proven"])),
    # --- dấu ---
    ("zero",         ("bằng 0", ["so0", "bang0", "null"])),
    ("duong",        ("thực > 0", ["pos", "positive"])),
    ("am",           ("thực < 0", ["neg", "negative"])),
    ("khong_am",     ("thực ≥ 0", ["nonneg"])),
    ("khong_duong",  ("thực ≤ 0", ["nonpos"])),
    # --- số học (chỉ cho số nguyên) ---
    ("chan",         ("số nguyên chẵn", ["even"])),
    ("le",           ("số nguyên lẻ", ["odd"])),
    ("nguyen_to",    ("số nguyên tố", ["prime"])),
    ("hop_so",       ("hợp số (nguyên > 1 không nguyên tố)", ["composite"])),
    ("chinh_phuong", ("số chính phương (n ≥ 0)", ["square", "perfect_square"])),
    ("lap_phuong",   ("lập phương đúng (k³, k nguyên)", ["cube", "perfect_cube"])),
    ("hoan_hao",     ("số hoàn hảo (6, 28, 496, ...)", ["perfect"])),
    ("fib",          ("số Fibonacci", ["fibonacci"])),
    ("tam_giac",     ("số tam giác n(n+1)/2", ["triangular"])),
    ("luy_thua_2",   ("lũy thừa của 2", ["pow2", "power_of_2"])),
    ("giai_thua_so", ("là giai thừa k! của một số k", ["factorial_number"])),
    # --- độ chính xác / cỡ ---
    ("xap_xi",       ("phân loại dựa trên dung sai (≈), không tuyệt đối", ["approx"])),
    ("chinh_xac",    ("giá trị chính xác tuyệt đối (int/Fraction/sympy)", ["exact"])),
    ("gan_nguyen",   ("rất gần số nguyên (<1e-6) nhưng không phải", ["near_int"])),
    ("gan_0",        ("khác 0 nhưng |y| < 1e-9", ["near_zero"])),
    ("doan_01",      ("thực thuộc [0, 1]", ["unit_interval", "in01"])),
    ("rat_lon",      ("|y| ≥ 1e15", ["huge", "big"])),
    ("rat_nho",      ("0 < |y| < 1e-15", ["tiny"])),
    ("da_tri",       ("dòng thuộc nhánh thứ 2 trở đi của hàm đa trị", ["branch"])),
    # --- kiểu Python gốc ---
    ("py_int",       ("kết quả gốc là int", [])),
    ("py_float",     ("kết quả gốc là float", [])),
    ("py_complex",   ("kết quả gốc là complex", [])),
    ("py_fraction",  ("kết quả gốc là Fraction", [])),
    ("py_mpf",       ("kết quả gốc là mpmath mpf/mpc", ["py_mpc"])),
    ("py_sympy",     ("kết quả gốc là biểu thức sympy", [])),
    ("py_decimal",   ("kết quả gốc là Decimal", [])),
    # --- loại điểm trên lưới ---
    ("diem_luoi",    ("điểm lưới thường", ["grid"])),
    ("diem_vc",      ("hàng giới hạn tại ±∞", ["at_inf"])),
    ("diem_tiem_can", ("điểm ±10^k quan sát tiệm cận", ["asymptotic"])),
])

BI_DANH = {}
for _ten, (_mt, _bd) in BANG_NHAN.items():
    BI_DANH[_ten] = _ten
    for _b in _bd:
        BI_DANH[_b] = _ten
        BI_DANH[_b.lower()] = _ten

_PY_TYPE_TAG = {"int": "py_int", "float": "py_float", "complex": "py_complex", "Fraction": "py_fraction",
                "mpf": "py_mpf", "mpc": "py_mpf", "Decimal": "py_decimal"}


def tao_nhan(kq):
    """Tập nhãn đầy đủ của một KetQua (tính lười, lưu cache)."""
    if kq._tags is not None:
        return kq._tags
    t = set()
    k = kq.kind
    if kq.py_type in _PY_TYPE_TAG:
        t.add(_PY_TYPE_TAG[kq.py_type])
    elif kq.py_type and kq.py_type not in ("NoneType",) and (sy is not None and kq.raw is not None and _la_sy(kq.raw)):
        t.add("py_sympy")
    if kq.chinh_xac:
        t.add("chinh_xac")
    if kq.xap_xi:
        t.add("xap_xi")
    if kq.nhanh > 0:
        t.add("da_tri")
    t.add({"lưới": "diem_luoi", "biên ∞": "diem_vc", "tiệm cận": "diem_tiem_can"}.get(kq.loai_diem, "diem_luoi"))

    if k == "err":
        t.update(("loi", "khong_ton_tai"))
    elif k == "nan":
        t.update(("nan", "khong_ton_tai"))
    elif k in ("pinf", "ninf", "cinf"):
        t.update(("vc", "ton_tai_vc"))
        t.add({"pinf": "vc_duong", "ninf": "vc_am", "cinf": "vc_phuc"}[k])
    else:
        t.update(("ton_tai", "ton_tai_vc", "huu_han", "moi_phuc"))
        _nhan_so(kq, t)
    kq._tags = frozenset(t)
    return kq._tags


def _nhan_so(kq, t):
    k = kq.kind
    Fre, Fim = kq.Fre, kq.Fim
    mod = kq.modul()
    if abs(mod - 1.0) <= 1e-9 and mod == mod:
        t.add("don_vi")
    if k == "complex":
        t.add("phuc")
        if Fre == 0:
            t.add("ao")
        if Fre.denominator == 1 and Fim.denominator == 1:
            t.add("gauss")
        if kq._huu_ti_dn(Fre) and kq._huu_ti_dn(Fim):
            t.add("phuc_huu_ti")
        if mod and mod < 1e-9:
            t.add("gan_0")
        return
    # ---- số thực ----
    t.add("thuc")
    if Fre == 0:
        t.update(("zero", "khong_am", "khong_duong", "doan_01"))
    elif Fre > 0:
        t.update(("duong", "khong_am"))
    else:
        t.update(("am", "khong_duong"))
    if 0 <= Fre <= 1:
        t.add("doan_01")
    a = abs(kq.re)
    if a >= 1e15:
        t.add("rat_lon")
    if 0 < a < 1e-15:
        t.add("rat_nho")
    if k == "int":
        n = int(Fre)
        t.update(("nguyen", "huu_ti"))
        if n >= 0:
            t.add("tu_nhien")
        if n > 0:
            t.add("nguyen_duong")
        if n < 0:
            t.add("nguyen_am")
        t.add("chan" if n % 2 == 0 else "le")
        if n.bit_length() <= _GIOI_HAN_BIT:
            if n > 1:
                p = la_nguyen_to(n)
                if p:
                    t.add("nguyen_to")
                elif p is False:
                    t.add("hop_so")
            if la_chinh_phuong(n):
                t.add("chinh_phuong")
            if la_lap_phuong(n):
                t.add("lap_phuong")
            if n > 0:
                if la_hoan_hao(n):
                    t.add("hoan_hao")
                if la_fibonacci(n):
                    t.add("fib")
                if la_tam_giac(n):
                    t.add("tam_giac")
                if la_luy_thua_2(n):
                    t.add("luy_thua_2")
                if n.bit_length() < 2000 and la_giai_thua(n):
                    t.add("giai_thua_so")
            elif n == 0:
                t.update(("chinh_phuong", "lap_phuong", "tam_giac", "fib"))
        return
    if k == "frac":
        t.update(("huu_ti", "phan_so"))
    elif k == "real":
        t.add("vo_ti")
        if kq.irr is True:
            t.add("vo_ti_chac")
    # gần nguyên / gần 0
    if k in ("frac", "real") and a < 1e300:
        d = abs(Fre - round(Fre))
        if 0 < d < Fraction(1, 10 ** 6):
            t.add("gan_nguyen")
    if 0 < a < 1e-9:
        t.add("gan_0")


def dac_diem_ngan(kq, toi_da=4):
    """Chuỗi ngắn các đặc điểm nổi bật (cho cột 'đặc điểm' trong bảng)."""
    t = tao_nhan(kq)
    thu_tu = ("nguyen_to", "hop_so", "chinh_phuong", "lap_phuong", "hoan_hao", "fib", "tam_giac",
              "luy_thua_2", "giai_thua_so", "chan", "le", "gauss", "ao", "don_vi", "gan_nguyen",
              "gan_0", "rat_lon", "rat_nho", "da_tri")
    ten_ngan = {"nguyen_to": "ng.tố", "hop_so": "hợp số", "chinh_phuong": "c.phương", "lap_phuong": "l.phương",
                "hoan_hao": "hoàn hảo", "fib": "Fib", "tam_giac": "t.giác", "luy_thua_2": "2^k",
                "giai_thua_so": "k!", "chan": "chẵn", "le": "lẻ", "gauss": "Gauss", "ao": "ảo",
                "don_vi": "|z|=1", "gan_nguyen": "≈nguyên", "gan_0": "≈0", "rat_lon": "rất lớn",
                "rat_nho": "rất nhỏ", "da_tri": "nhánh%d" % kq.nhanh}
    out = [ten_ngan[k] for k in thu_tu if k in t]
    return ", ".join(out[:toi_da])


# ===========================================================================
#  12. BỘ LỌC  (biểu thức logic trên nhãn + giá trị)
# ===========================================================================
class LoiBoLoc(Exception):
    pass


_BIEN_DONG = ("x", "y", "re", "im", "mod", "arg", "kieu", "nhanh", "stt", "diem", "loi_msg", "bd")
_HAM_LOC = {
    "abs": abs, "round": round, "min": min, "max": max, "int": int, "float": float,
    "floor": math.floor, "ceil": math.ceil, "sqrt": lambda v: math.sqrt(v), "sin": math.sin,
    "cos": math.cos, "tan": math.tan, "log": math.log, "exp": math.exp, "len": len,
    "isclose": lambda a, b, tol=1e-9: abs(a - b) <= tol * max(1.0, abs(a), abs(b)),
    "isnan": lambda v: v != v, "isinf": lambda v: isinstance(v, float) and math.isinf(v),
    "isfinite": lambda v: not (v != v or (isinstance(v, float) and math.isinf(v))),
    "gcd": math.gcd, "pi": math.pi, "e": math.e, "inf": INF, "nan": NAN,
    "True": True, "False": False, "None": None,
}


class _NsLoc(dict):
    """Namespace động cho từng dòng: biến + nhãn."""
    __slots__ = ("kq", "tags", "cache")

    def dat(self, kq):
        self.kq = kq
        self.tags = tao_nhan(kq)
        self.clear()

    def __missing__(self, ten):
        kq = self.kq
        if ten in BI_DANH:
            return BI_DANH[ten] in self.tags
        low = ten.lower()
        if low in BI_DANH:
            return BI_DANH[low] in self.tags
        v = None
        if ten == "x":
            v = kq.x
        elif ten == "y":
            v = kq.gia_tri_py()
        elif ten == "re":
            v = kq.re
        elif ten == "im":
            v = kq.im
        elif ten == "mod":
            v = kq.modul()
        elif ten == "arg":
            v = kq.goc()
        elif ten == "kieu":
            v = kq.ten_kieu()
        elif ten == "nhanh":
            v = kq.nhanh
        elif ten == "stt":
            v = kq.stt
        elif ten == "diem":
            v = kq.loai_diem
        elif ten == "loi_msg":
            v = kq.loi
        elif ten == "bd":
            v = kq.bd()
        else:
            raise KeyError(ten)
        self[ten] = v
        return v


_AST_LOC_OK = (ast.Expression, ast.BoolOp, ast.UnaryOp, ast.BinOp, ast.Compare, ast.Name, ast.Constant,
               ast.Call, ast.Tuple, ast.List, ast.IfExp, ast.Load, ast.operator, ast.unaryop,
               ast.boolop, ast.cmpop, ast.expr_context)


class BoLoc:
    """
    Cú pháp:   tên_nhãn  |  so sánh  |  and / or / not  (hoặc  &  |  !  ~)
    Ví dụ:     int and even          nguyên_to or square
               phuc and re>0         -3<=x<=3 and not loi
               kieu == 'ERR'         y>0 and not nguyen    isclose(y, 1)
    """

    def __init__(self, van_ban):
        self.van_ban = (van_ban or "").strip()
        self.code = None
        if not self.van_ban or self.van_ban.lower() in ("all", "tat_ca", "off", "none"):
            self.van_ban = ""
            return
        s = self.van_ban
        s = s.replace("&&", " and ").replace("||", " or ")
        s = re.sub(r"&", " and ", s)
        s = re.sub(r"\|", " or ", s)
        s = re.sub(r"!(?!=)", " not ", s)
        s = re.sub(r"~", " not ", s)
        s = s.replace("≥", ">=").replace("≤", "<=").replace("≠", "!=").replace("∞", "inf")
        s = re.sub(r"(?<![<>=!])=(?!=)", "==", s)
        s = re.sub(r"\bvà\b", " and ", s)
        s = re.sub(r"\bhoặc\b", " or ", s)
        s = re.sub(r"\bkhông\b(?=\s+[A-Za-z_(])", " not ", s)
        try:
            cay = ast.parse(s.strip(), mode="eval")
        except SyntaxError as ex:
            raise LoiBoLoc("cú pháp bộ lọc sai: %s  (gõ  help loc)" % ex.msg)
        for n in ast.walk(cay):
            if not isinstance(n, _AST_LOC_OK):
                raise LoiBoLoc("bộ lọc không cho phép: %s" % type(n).__name__)
            if isinstance(n, ast.Name):
                self._kiem_tra_ten(n.id)
            if isinstance(n, ast.Call) and not (isinstance(n.func, ast.Name) and n.func.id in _HAM_LOC):
                raise LoiBoLoc("chỉ gọi được các hàm: %s" % ", ".join(k for k in _HAM_LOC if callable(_HAM_LOC[k])))
        self.nguon_py = s.strip()
        self.code = compile(cay, "<loc>", "eval")
        self.ns = _NsLoc()
        self.glob = {"__builtins__": {}}
        self.glob.update(_HAM_LOC)

    @staticmethod
    def _kiem_tra_ten(ten):
        if ten in BI_DANH or ten.lower() in BI_DANH or ten in _BIEN_DONG or ten in _HAM_LOC:
            return
        tat_ca = list(BI_DANH) + list(_BIEN_DONG)
        g = difflib.get_close_matches(ten, tat_ca, n=3, cutoff=0.55)
        raise LoiBoLoc("nhãn/biến không biết: '%s'%s  (gõ  nhan  để xem danh sách)" % (
            ten, " — ý bạn là: " + ", ".join(g) if g else ""))

    def khop(self, kq):
        if self.code is None:
            return True
        self.ns.dat(kq)
        try:
            return bool(eval(self.code, self.glob, self.ns))   # noqa: S307
        except Exception:
            return False

    def loc(self, rows):
        if self.code is None:
            return list(rows)
        return [r for r in rows if self.khop(r)]

    def __bool__(self):
        return self.code is not None


# ===========================================================================
#  13. PHÂN TÍCH: min / max / cực trị / nghiệm / giới hạn / tiệm cận
# ===========================================================================
def _khoa_so_sanh(kq, do):
    """Khóa so sánh (Fraction hoặc float) cho một KetQua theo 'do'; None nếu không áp dụng."""
    if do == "y":
        return kq.Fre if kq.la_thuc else None
    if kq.kind not in ("int", "frac", "real", "complex"):
        return None
    if do == "re":
        return kq.Fre
    if do == "im":
        return kq.Fim
    if do == "abs":
        return kq.modul()
    if do == "arg":
        return kq.goc()
    return None


def _chon_do(rows, do):
    if do != "auto":
        return do
    co_thuc = any(r.la_thuc for r in rows)
    return "y" if co_thuc or not any(r.kind == "complex" for r in rows) else "abs"


def _fmt_khoa(v):
    if isinstance(v, Fraction):
        return dinh_dang_x(v) if v.denominator == 1 or len(str(v.denominator)) < 14 else dinh_dang_float(_float_an_toan(v))
    return dinh_dang_float(v)


def lenh_minmax(ds, che="both", do="auto"):
    rows = [r for r in ds.rows if not r.x_vc]
    do = _chon_do(rows, do)
    ung = [(r, _khoa_so_sanh(r, do)) for r in rows]
    ung = [(r, k) for r, k in ung if k is not None and k == k]
    nhan_do = {"y": "y (số thực)", "re": "Re(y)", "im": "Im(y)", "abs": "|y|", "arg": "arg(y)"}[do]
    print(dam("Tiêu chí so sánh: %s   | số điểm hợp lệ: %d / %d" % (nhan_do, len(ung), len(ds.rows))))
    if not ung:
        in_canh_bao("không có điểm nào hợp lệ để so sánh (toàn ERR/NaN/∞?). Thử  min abs  nếu có số phức.")
        return
    loi = sum(1 for r in ds.rows if r.kind in ("err", "nan"))
    if loi:
        print(xam("  (bỏ qua %d điểm ERR/NaN — có thể là cực điểm / ngoài miền)" % loi))

    def in_cuc(ten, ham_chon, so_sanh_vc):
        best = ham_chon(k for _, k in ung)
        dong = [r for r, k in ung if k == best]
        xs = ", ".join(r.x_txt() for r in dong[:6]) + (" … (+%d điểm nữa)" % (len(dong) - 6) if len(dong) > 6 else "")
        r0 = dong[0]
        print("  %s = %s   tại x = %s   %s" % (dam(ten), xanh_la(_fmt_khoa(best)), xs, xam("[%s]" % r0.ten_kieu())))
        # ±∞ ở biên
        for r in ds.rows:
            if r.x_vc:
                if r.kind in ("pinf", "ninf"):
                    huong = "+∞" if r.kind == "pinf" else "-∞"
                    if (ten.startswith("MAX") and r.kind == "pinf") or (ten.startswith("MIN") and r.kind == "ninf"):
                        print("      %s  hàm không bị chặn: giới hạn tại x=%s là %s (cận %s = %s)" % (
                            vang("!"), r.x_txt(), huong, "trên" if ten.startswith("MAX") else "dưới", huong))
                else:
                    kk = _khoa_so_sanh(r, do)
                    if kk is not None and kk == kk and so_sanh_vc(kk, best):
                        print("      %s  cận %s %s = %s tại x→%s (không đạt được, chỉ tiệm cận)" % (
                            vang("!"), "trên" if ten.startswith("MAX") else "dưới",
                            "sup" if ten.startswith("MAX") else "inf", _fmt_khoa(kk), r.x_txt()))
    if che in ("both", "min"):
        in_cuc("MIN", min, lambda a, b: a < b)
    if che in ("both", "max"):
        in_cuc("MAX", max, lambda a, b: a > b)
    # số phức: kèm theo modul
    if do == "y" and any(r.kind == "complex" for r in rows):
        print(xam("  (còn có giá trị phức: dùng  min abs / max abs  để so sánh theo modul)"))


# ---------------------------------------------------------------------------
#  cực trị
# ---------------------------------------------------------------------------
def _tach_doan(rows):
    """Các đoạn liên tiếp (không bị ERR chen giữa) của giá trị thực trên lưới, theo x tăng dần."""
    luoi = [r for r in rows if r.loai_diem == "lưới" and r.nhanh == 0]
    try:
        luoi.sort(key=lambda r: float(r.x))
    except Exception:
        pass
    doan, cur = [], []
    for r in luoi:
        if r.la_thuc:
            cur.append(r)
        else:
            if cur:
                doan.append(cur)
            cur = []
    if cur:
        doan.append(cur)
    return doan


def _cuc_tri_roi_rac(doan):
    """[(loai 'max'|'min', hang_dau, hang_cuoi, ke_truoc, ke_sau)] trong mỗi đoạn."""
    kq = []
    for seg in doan:
        nhom = []
        for r in seg:
            if nhom and nhom[-1][0].Fre == r.Fre:
                nhom[-1].append(r)
            else:
                nhom.append([r])
        for i in range(1, len(nhom) - 1):
            v, a, b = nhom[i][0].Fre, nhom[i - 1][0].Fre, nhom[i + 1][0].Fre
            if v > a and v > b:
                kq.append(("max", nhom[i][0], nhom[i][-1], nhom[i - 1][-1], nhom[i + 1][0]))
            elif v < a and v < b:
                kq.append(("min", nhom[i][0], nhom[i][-1], nhom[i - 1][-1], nhom[i + 1][0]))
    return kq


def _tinh_toi_uu(f, a, b, huong):
    """Tìm cực trị liên tục trong [a,b]. huong = 'min' | 'max'. Trả về (x*, f(x*))."""
    g = (lambda t: f(t)) if huong == "min" else (lambda t: -f(t))
    if sp_opt is not None:
        try:
            res = sp_opt.minimize_scalar(g, bounds=(a, b), method="bounded", options={"xatol": 1e-13, "maxiter": 500})
            x = float(res.x)
            return x, f(x)
        except Exception:
            pass
    gr = (math.sqrt(5) - 1) / 2
    c, d = b - gr * (b - a), a + gr * (b - a)
    fc, fd = g(c), g(d)
    for _ in range(200):
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - gr * (b - a)
            fc = g(c)
        else:
            a, c, fc = c, d, fd
            d = a + gr * (b - a)
            fd = g(d)
        if abs(b - a) < 1e-14 * (1 + abs(a)):
            break
    x = (a + b) / 2
    return x, f(x)


def nhan_dang_gia_tri(v):
    """Thử nhận dạng số thực v: ≈ nguyên / phân số / bội của π, e, √2 ... Trả về chuỗi hoặc ''."""
    if v != v or math.isinf(v):
        return ""
    if abs(v) < 1e-7:
        return "0"
    if abs(v - round(v)) <= 1e-9 * max(1.0, abs(v)) and abs(v) < 1e15:
        return str(int(round(v)))
    fr = Fraction(v).limit_denominator(1000)
    if abs(float(fr) - v) <= 1e-10 * max(1, abs(v)):
        return "%d/%d" % (fr.numerator, fr.denominator)
    if mp is not None:
        try:
            with mp.workdps(15):
                s = mp.identify(v, ["pi", "e", "sqrt(2)", "sqrt(3)", "log(2)"], tol=1e-11, maxcoeff=40)
            if s and len(s) < 40:
                if sy is not None:
                    try:
                        return str(sy.sympify(s.replace("^", "**")))
                    except Exception:
                        pass
                return s.replace("**", "^")
        except Exception:
            pass
    return ""


def lenh_cuctri(ds, do="auto"):
    bt, rows = ds.bt, ds.rows
    do = _chon_do([r for r in rows if not r.x_vc], do)
    if do != "y":
        in_canh_bao("cực trị chỉ khảo sát trên giá trị thực y. Hàm này cho số phức -> xét |y| bằng cách dùng hàm abs(...) trong phương trình.")
    f = bt.ham_float("thuc" if bt.ctx.che_do == "thuc" else "tu_dong")
    # ---- 1. rời rạc + tinh chỉnh liên tục ----
    doan = _tach_doan(rows)
    cand = _cuc_tri_roi_rac(doan)
    print(dam("▌ Cực trị địa phương (rời rạc trên lưới, tinh chỉnh liên tục)"))
    if not cand:
        print(xam("  không phát hiện cực trị trong lòng lưới (hàm đơn điệu / hằng / lưới quá thưa)."))
    ket_qua = []
    for loai, r1, r2, tr, sau in cand[:CFG.so_cuc_tri_toi_da]:
        a, b = float(tr.x), float(sau.x)
        if r1.Fre == r2.Fre and r1 is not r2:
            pass
        x_best, y_best = None, None
        try:
            xs, ys = _tinh_toi_uu(f, a, b, loai)
            yg = float(r1.Fre)
            if ys == ys and ((loai == "max" and ys >= yg - 1e-12 * (1 + abs(yg))) or (loai == "min" and ys <= yg + 1e-12 * (1 + abs(yg)))):
                x_best, y_best = xs, ys
        except Exception:
            pass
        if x_best is None:
            x_best, y_best = float(r1.x), float(r1.Fre)
        ket_qua.append((loai, x_best, y_best, r1, r2))
    for loai, xb, yb, r1, r2 in ket_qua:
        kqy = KetQua.tu_gia_tri(xb, yb, NgCanh("py", "thuc"))
        nx, ny = nhan_dang_gia_tri(xb), nhan_dang_gia_tri(yb)
        mui = xanh_la("▲ CỰC ĐẠI") if loai == "max" else do_("▼ CỰC TIỂU")
        gx = "x ≈ %s" % dinh_dang_float(xb, 14) + (" = %s" % nx if nx and nx != dinh_dang_float(xb, 14) else "")
        gy = "y ≈ %s" % dinh_dang_float(yb, 14) + (" = %s" % ny if ny and ny != dinh_dang_float(yb, 14) else "")
        phang = "  [đoạn bằng nhau từ x=%s đến %s]" % (r1.x_txt(), r2.x_txt()) if r1 is not r2 else ""
        print("  %s   %s ;  %s   %s%s" % (mui, gx, gy, xam("(%s)" % kqy.ten_kieu()), phang))
    if len(cand) > CFG.so_cuc_tri_toi_da:
        print(xam("  … còn %d cực trị nữa (hàm dao động nhiều)" % (len(cand) - CFG.so_cuc_tri_toi_da)))
    # ---- 2. chính xác bằng sympy ----
    bs = bt.bieu_thuc_sympy()
    if bs is not None and sy is not None:
        e, X = bs
        print(dam("▌ Điểm dừng chính xác  f'(x) = 0  (sympy, trên ℝ)"))

        def giai():
            d1 = sy.diff(e, X)
            Xr = sy.Symbol(X.name, real=True)
            return sy.solveset(d1.subs(X, Xr), Xr, domain=sy.S.Reals), sy.diff(e, X, 2), Xr
        ok, v = chay_co_thoi_gian(giai)
        if not ok:
            print(xam("  không giải được chính xác (%s)." % v))
        else:
            tap, d2, Xr = v
            if isinstance(tap, sy.FiniteSet):
                if len(tap) == 0:
                    print(xam("  f'(x) = 0 vô nghiệm thực: không có cực trị."))
                for p in sorted(tap, key=lambda t: float(sy.N(t))):
                    try:
                        gt = sy.simplify(e.subs(X, p))
                        s2 = d2.subs(X, p)
                        s2n = sy.N(s2)
                        loai = "cực đại" if s2n < 0 else ("cực tiểu" if s2n > 0 else "cần xét thêm (f''=0)")
                        print("  x = %s ≈ %s  ->  f = %s ≈ %s   %s" % (p, dinh_dang_float(float(sy.N(p)), 12), gt,
                                                               dinh_dang_float(float(sy.N(gt)), 12) if gt.is_real else sy.N(gt), loai))
                    except Exception as ex:  # noqa
                        print("  x = %s   (không xét được f'': %s)" % (p, str(ex)[:50]))
            else:
                print("  tập nghiệm:", tap)
    # ---- 3. toàn cục trên lưới ----
    print(dam("▌ Toàn cục trên lưới (kèm cực trị đã tinh chỉnh)"))
    lenh_minmax(ds, "both", "y" if do == "y" else do)
    mx = [k for k in ket_qua if k[0] == "max"]
    mn = [k for k in ket_qua if k[0] == "min"]
    gr_ = [r for r in rows if r.la_thuc and not r.x_vc]
    if gr_ and (mx or mn):
        gmax, gmin = max(float(r.Fre) for r in gr_), min(float(r.Fre) for r in gr_)
        if mx:
            b = max(mx, key=lambda k: k[2])
            if b[2] > gmax + 1e-12 * (1 + abs(gmax)):
                print("  MAX liên tục (tinh chỉnh) ≈ %s tại x ≈ %s  (tốt hơn điểm lưới)" % (
                    dinh_dang_float(b[2], 14), dinh_dang_float(b[1], 14)))
        if mn:
            b = min(mn, key=lambda k: k[2])
            if b[2] < gmin - 1e-12 * (1 + abs(gmin)):
                print("  MIN liên tục (tinh chỉnh) ≈ %s tại x ≈ %s  (tốt hơn điểm lưới)" % (
                    dinh_dang_float(b[2], 14), dinh_dang_float(b[1], 14)))
    # ---- 4. cảnh báo ----
    n_loi = [r for r in rows if r.kind in ("err", "nan") and not r.x_vc]
    if n_loi:
        print(xam("  lưu ý: %d điểm ERR/NaN có thể chứa cực điểm hay tiệm cận đứng (xem  tiemcan)." % len(n_loi)))


# ---------------------------------------------------------------------------
#  nghiệm  F(x) = 0
# ---------------------------------------------------------------------------
def _chia_doi_nghiem(f, a, b, fa, fb):
    for _ in range(200):
        m = 0.5 * (a + b)
        fm = f(m)
        if fm != fm:
            return None
        if fm == 0 or abs(b - a) < 1e-15 * (1 + abs(m)):
            return m
        if (fa < 0) == (fm < 0):
            a, fa = m, fm
        else:
            b, fb = m, fm
    return 0.5 * (a + b)


def lenh_nghiem(ds):
    bt, rows, mien = ds.bt, ds.rows, ds.mien
    f = bt.ham_float("thuc" if bt.ctx.che_do == "thuc" else "tu_dong")
    print(dam("▌ Nghiệm của %s" % ("F(x) = 0  (F = VT − VP)" if bt.kieu == "phuong_trinh" else "f(x) = 0")))
    # ---- 1. nghiệm thực số học ----
    nghiem_thuc = []
    for r in rows:
        if r.la_thuc and r.Fre == 0 and not r.x_vc and r.nhanh == 0:
            nghiem_thuc.append(float(r.x))
    for seg in _tach_doan(rows):
        for p, q in zip(seg, seg[1:]):
            if p.Fre != 0 and q.Fre != 0 and (p.Fre < 0) != (q.Fre < 0):
                a, b = float(p.x), float(q.x)
                m = _chia_doi_nghiem(f, a, b, float(p.Fre), float(q.Fre))
                if m is not None:
                    fm = f(m)
                    scale = max(abs(float(p.Fre)), abs(float(q.Fre)), 1.0)
                    if fm == fm and abs(fm) <= 1e-6 * scale:       # loại "nghiệm" giả do cực điểm
                        nghiem_thuc.append(m)
    nghiem_thuc = sorted(set(round(v, 12) for v in nghiem_thuc))
    print(xam("  nghiệm thực trên lưới (đổi dấu / bằng 0):"))
    if nghiem_thuc:
        for v in nghiem_thuc[:60]:
            nd = nhan_dang_gia_tri(v)
            print("    x ≈ %s%s" % (dinh_dang_float(v, 14), "  = %s" % nd if nd and nd != dinh_dang_float(v, 14) else ""))
    else:
        print("    (không có)")
    # ---- 2. tất cả nghiệm phức (sympy) ----
    bs = bt.bieu_thuc_sympy()
    if bs is None or sy is None:
        print(xam("  (không có dạng sympy -> chỉ có nghiệm thực số học ở trên)"))
        return
    e, X = bs
    print(xam("  toàn bộ nghiệm trong ℂ (sympy):"))
    ok, v = chay_co_thoi_gian(lambda: sy.solveset(e, X, domain=sy.S.Complexes))
    if ok and isinstance(v, sy.FiniteSet):
        for p in sorted(v, key=lambda t: (float(sy.re(sy.N(t))), float(sy.im(sy.N(t))))):
            kq = KetQua.tu_gia_tri(None, p, NgCanh("sym", "tu_dong"))
            val = sy.N(p, 15)
            print("    x = %s   ≈ %s   %s" % (p, val, xam("[%s]" % kq.ten_kieu())))
        return
    if ok and v is not None and not isinstance(v, sy.ConditionSet):
        print("    tập nghiệm:", v)
        return
    # đa thức: nroots
    try:
        if e.is_polynomial(X):
            P = sy.Poly(e, X)
            if P.degree() > 0:
                for z in P.nroots(n=15, maxsteps=500):
                    kq = KetQua.tu_gia_tri(None, complex(z), NgCanh("py", "phuc"))
                    print("    x ≈ %s   %s" % (z, xam("[%s]" % kq.ten_kieu())))
                return
    except Exception:
        pass
    print(xam("    sympy không giải được dạng đóng; thử tìm nghiệm phức bằng Newton:"))
    _nghiem_phuc_newton(bt)


def _nghiem_phuc_newton(bt, so_hat=12, R=6.0):
    g = bt.ham_phuc()
    nghiem = []
    h = 1e-7
    for i in range(so_hat):
        for j in range(so_hat):
            z = complex(-R + 2 * R * i / (so_hat - 1), -R + 2 * R * j / (so_hat - 1))
            for _ in range(80):
                fz = g(z)
                if fz != fz:
                    break
                dz = (g(z + h) - g(z - h)) / (2 * h)
                if dz == 0 or dz != dz:
                    break
                z2 = z - fz / dz
                if abs(z2 - z) < 1e-14 * (1 + abs(z)):
                    z = z2
                    break
                z = z2
            fz = g(z)
            if fz == fz and abs(fz) < 1e-9 and abs(z) < 1e6:
                if not any(abs(z - w) < 1e-7 for w in nghiem):
                    nghiem.append(z)
    for z in sorted(nghiem, key=lambda t: (round(t.real, 6), round(t.imag, 6)))[:40]:
        z = complex(round(z.real, 12) + 0.0, round(z.imag, 12) + 0.0)
        kq = KetQua.tu_gia_tri(None, z, NgCanh("py", "phuc"))
        print("    x ≈ %s   %s" % (z, xam("[%s]" % kq.ten_kieu())))
    if not nghiem:
        print("    (không tìm được nghiệm phức trong |Re|,|Im| ≤ %g)" % R)


# ---------------------------------------------------------------------------
#  giới hạn + tiệm cận
# ---------------------------------------------------------------------------
def _uoc_luong_chuoi(f_mp, xs):
    gt = []
    for xv in xs:
        try:
            with mp.workdps(60):
                r = f_mp(xv)
                if isinstance(r, (list, tuple, set)):
                    r = list(r)[0]
                c = _ve_complex(_sang_mp(r))
            if c == c:
                gt.append(c)
        except Exception:
            continue
    if len(gt) < 4:
        raise LoiGioiHan("không đủ điểm hợp lệ")
    mod = [abs(v) for v in gt]
    cuoi = gt[-3:]
    sai = max(abs(cuoi[0] - cuoi[1]), abs(cuoi[1] - cuoi[2]))
    if sai <= 1e-8 * (1 + abs(cuoi[2])) and sai <= abs(gt[-4] - gt[-3]) + 1e-300:
        v = cuoi[2]
        return v.real if abs(v.imag) <= 1e-12 * max(1, abs(v.real)) else v
    if mod[-1] > 1e8 and all(mod[i] > mod[i - 1] for i in range(len(mod) - 3, len(mod))):
        v = gt[-1]
        if abs(v.imag) <= 1e-9 * abs(v.real):
            return INF if v.real > 0 else -INF
    raise LoiGioiHan("không hội tụ")


def gioi_han_mot_phia(bt, x0, dau):
    """Giới hạn x -> x0 (x0 hữu hạn Fraction/float) từ phía dau=+1 (phải) / -1 (trái). Trả về raw hoặc ném lỗi."""
    if sy is not None:
        bs = bt.bieu_thuc_sympy()
        if bs is not None:
            e, X = bs
            ok, v = chay_co_thoi_gian(lambda: sy.limit(e, X, _sang_sy(x0), "+" if dau > 0 else "-"))
            if ok and v is not None and not (isinstance(v, sy.Basic) and (v.has(sy.Limit) or v.has(sy.AccumBounds) or v.has(sy.nan))):
                return v
    f_mp = bt.ham_mp("phuc")
    if f_mp is None:
        raise LoiGioiHan("cần sympy hoặc mpmath")
    with mp.workdps(60):
        x0m = _sang_mp(x0) if not isinstance(x0, float) else mp.mpf(x0)
        x0m = mp.mpf(x0m) if isinstance(x0m, int) else x0m
        xs = [x0m + dau * mp.mpf(10) ** (-k) for k in (3, 5, 7, 9, 11, 13, 16)]
    return _uoc_luong_chuoi(f_mp, xs)


def lenh_gioihan(ds, txt):
    bt = ds.bt
    try:
        x0 = doc_gia_tri(txt)
    except LoiMien as ex:
        in_loi(str(ex))
        return
    print(dam("▌ Giới hạn của f tại x → %s" % dinh_dang_x(x0)))

    def in_gh(nhan, fn):
        try:
            v = fn()
            kq = KetQua.tu_gia_tri(None, v, NgCanh("sym" if _la_sy(v) else "py", "tu_dong"))
            print("  %-22s = %s   %s" % (nhan, xanh_la(kq.bd()), xam("[%s]" % kq.ten_kieu())))
            return kq
        except LoiGioiHan as ex:
            print("  %-22s : %s" % (nhan, vang(str(ex))))
        except Exception as ex:  # noqa
            print("  %-22s : %s" % (nhan, do_(str(ex)[:80])))
    if _la_vc(x0):
        in_gh("lim x→%s" % dinh_dang_x(x0), lambda: gioi_han_vo_cuc(bt, 1 if x0 > 0 else -1)[0])
        return
    kt = in_gh("lim x→%s⁺ (phải)" % dinh_dang_x(x0), lambda: gioi_han_mot_phia(bt, x0, 1))
    kn = in_gh("lim x→%s⁻ (trái)" % dinh_dang_x(x0), lambda: gioi_han_mot_phia(bt, x0, -1))
    if kt is not None and kn is not None:
        if kt.kind == kn.kind and kt.kind in ("pinf", "ninf"):
            print("  → giới hạn hai phía = %s : tiệm cận đứng x = %s" % (kt.bd(), dinh_dang_x(x0)))
        elif kt.kind in ("int", "frac", "real", "complex") and kn.kind == kt.kind and kt.Fre == kn.Fre and kt.Fim == kn.Fim:
            print("  → giới hạn hai phía tồn tại = %s" % kt.bd())
        else:
            print("  → giới hạn trái ≠ phải: giới hạn hai phía KHÔNG tồn tại")
    try:
        gt = bt.tinh(x0)
        k = KetQua.tu_gia_tri(x0, gt, bt.ctx)
        print("  giá trị f(%s) = %s   %s" % (dinh_dang_x(x0), k.bd(), xam("[%s]" % k.ten_kieu())))
    except Exception as ex:  # noqa
        print("  giá trị f(%s): %s" % (dinh_dang_x(x0), do_(mo_ta_loi(ex)[0])))


def lenh_tiemcan(ds):
    bt, rows = ds.bt, ds.rows
    print(dam("▌ Tiệm cận"))
    # --- đứng ---
    luoi = sorted([r for r in rows if r.loai_diem == "lưới" and r.nhanh == 0], key=lambda r: float(r.x))
    ung = []
    for i, r in enumerate(luoi):
        if r.kind in ("err", "nan", "pinf", "ninf", "cinf") or r.kind == "err":
            ung.append(r)
    dung = []
    for r in ung[:40]:
        x0 = r.x if not isinstance(r.x, float) else Fraction(repr(r.x))
        try:
            p = gioi_han_mot_phia(bt, x0, 1)
            t = gioi_han_mot_phia(bt, x0, -1)
        except Exception:  # noqa
            continue
        kp = KetQua.tu_gia_tri(None, p, NgCanh("sym" if _la_sy(p) else "py", "tu_dong"))
        kt = KetQua.tu_gia_tri(None, t, NgCanh("sym" if _la_sy(t) else "py", "tu_dong"))
        if kp.kind in ("pinf", "ninf") or kt.kind in ("pinf", "ninf"):
            dung.append((r.x, kt.bd(), kp.bd()))
        elif kp.kind in ("int", "frac", "real") and kt.kind == kp.kind and kp.Fre == kt.Fre:
            print("  điểm x = %s: ERR nhưng có giới hạn hữu hạn %s  -> 'lỗ thủng' (khử được)" % (dinh_dang_x(r.x), kp.bd()))
    if dung:
        for x0, tr, ph in dung:
            print("  tiệm cận đứng:  x = %s    (trái → %s, phải → %s)" % (dinh_dang_x(x0), tr, ph))
    else:
        print(xam("  không phát hiện tiệm cận đứng trong lưới."))
    # --- ngang / xiên ---
    f_mp = bt.ham_mp("phuc")
    for dau, ten in ((1, "+∞"), (-1, "-∞")):
        try:
            v, nguon, _ = gioi_han_vo_cuc(bt, dau)
            kq = KetQua.tu_gia_tri(None, v, NgCanh("sym" if _la_sy(v) else "py", "tu_dong"))
            if kq.la_thuc:
                print("  tiệm cận ngang khi x→%s:  y = %s" % (ten, kq.bd()))
                continue
            if kq.kind in ("pinf", "ninf") and f_mp is not None:
                xs = [dau * mp.mpf(10) ** k for k in (4, 6, 9, 12, 15, 18, 24)]
                try:
                    m = _uoc_luong_chuoi(lambda xv: _chia_mp(f_mp(xv), xv), xs)
                except LoiGioiHan:
                    print("  khi x→%s: f → ∞ nhanh hơn tuyến tính (không có tiệm cận xiên)" % ten)
                    continue
                if isinstance(m, complex) or m in (INF, -INF) or m == 0:
                    print("  khi x→%s: không có tiệm cận xiên" % ten)
                    continue
                m_fr = Fraction(m).limit_denominator(1000)
                if abs(float(m_fr) - m) < 1e-8 * max(1, abs(m)):
                    m = m_fr
                    mm = mp.mpf(m.numerator) / m.denominator
                else:
                    mm = mp.mpf(m)
                try:
                    b = _uoc_luong_chuoi(lambda xv: f_mp(xv)[0] - mm * xv if isinstance(f_mp(xv), (list, tuple)) else f_mp(xv) - mm * xv, xs)
                except LoiGioiHan:
                    print("  khi x→%s: f/x → %s nhưng f − %s·x không hội tụ" % (ten, m, m))
                    continue
                if isinstance(b, complex) or b in (INF, -INF):
                    print("  khi x→%s: không có tiệm cận xiên" % ten)
                    continue
                b_fr = Fraction(b).limit_denominator(1000)
                bb = b_fr if abs(float(b_fr) - b) < 1e-8 * max(1, abs(b)) else b
                ms = dinh_dang_x(m) if isinstance(m, Fraction) else dinh_dang_float(m)
                he_so = "x" if ms == "1" else "-x" if ms == "-1" else ms + "·x"
                bs_ = dinh_dang_x(abs(bb)) if isinstance(bb, Fraction) else dinh_dang_float(abs(b))
                if bs_ == "0":
                    print("  tiệm cận xiên khi x→%s:  y = %s" % (ten, he_so))
                else:
                    print("  tiệm cận xiên khi x→%s:  y = %s %s %s" % (ten, he_so, "-" if b < 0 else "+", bs_))
        except LoiGioiHan as ex:
            print("  khi x→%s: %s" % (ten, xam(str(ex))))


def _chia_mp(r, xv):
    if isinstance(r, (list, tuple, set)):
        r = list(r)[0]
    return r / xv


# ===========================================================================
#  14. HIỂN THỊ: bảng, thống kê, xuất file
# ===========================================================================
def _mau_theo_kind(kq, s):
    k = kq.kind
    if k in ("err", "nan"):
        return do_(s)
    if k in ("pinf", "ninf", "cinf"):
        return vang(s)
    if k == "complex":
        return tim(s)
    if k == "int":
        return xanh_la(s)
    if k == "frac":
        return lam(s)
    return s


def in_bang(rows, tong=None, tieu_de=None):
    """In bảng các dòng KetQua."""
    if not rows:
        print(xam("(danh sách trống)"))
        return
    cot_dd = CFG.cot_dac_diem
    wx = min(18, max(3, max(len(r.x_txt()) for r in rows)))
    wy = min(52, max(8, max(len(r.bd()) for r in rows)))
    wk = max(7, max(len(r.ten_kieu()) for r in rows))
    wd = 9
    ws = max(3, len(str(max(r.stt for r in rows))))
    cot = [can_le("#", ws, False), can_le("x", wx, False), can_le("y = f(x)", wy), can_le("kiểu", wk),
           "∃ ", can_le("điểm", wd)]
    if cot_dd:
        cot.append("đặc điểm")
    dau = " │ ".join(cot)
    print(dam(dau))
    print(xam("─" * min(do_rong_hien_thi(dau) + 12, 150)))
    for r in rows:
        y = r.bd()
        if len(y) > wy:
            y = y[: wy - 1] + "…"
        te = r.ten_kieu()
        diem = {"lưới": "", "biên ∞": "biên ∞", "tiệm cận": "tiệm cận"}.get(r.loai_diem, r.loai_diem)
        if r.nhanh:
            diem = (diem + " nhánh%d" % r.nhanh).strip()
        dong = [xam(can_le(str(r.stt), ws, False)), can_le(cat_ngan(r.x_txt(), wx), wx, False),
                _mau_theo_kind(r, can_le(y, wy)), _mau_theo_kind(r, can_le(te, wk)),
                _mau_theo_kind(r, can_le(r.ton_tai, 2)), xam(can_le(diem, wd))]
        if cot_dd:
            dd = dac_diem_ngan(r)
            if r.ghi_chu and r.x_vc:
                dd = (dd + " " if dd else "") + "[lim]"
            dong.append(xam(dd))
        print(" │ ".join(dong))


def thong_ke(rows):
    """Phân bố kiểu số + nhãn."""
    if not rows:
        print(xam("(trống)"))
        return
    dem = collections.Counter(r.ten_kieu().lstrip("≈") for r in rows)
    n = len(rows)
    print(dam("Phân bố KIỂU SỐ (%d dòng):" % n))
    for k, c in dem.most_common():
        thanh = "█" * max(1, int(30 * c / n))
        print("  %-14s %7d  %5.1f%%  %s" % (k, c, 100.0 * c / n, xam(thanh)))
    ex = collections.Counter(r.ton_tai for r in rows)
    print(dam("Tồn tại:"), "  ".join("%s=%d" % (k, ex.get(k, 0)) for k in ("∃", "∃∞", "∄")))
    cnt = collections.Counter()
    for r in rows:
        cnt.update(tao_nhan(r))
    an = {"py_int", "py_float", "py_complex", "py_fraction", "py_mpf", "py_sympy", "py_decimal", "diem_luoi",
          "moi_phuc", "ton_tai_vc"}
    parts = ["%s=%d" % (k, v) for k, v in sorted(cnt.items(), key=lambda t: (-t[1], t[0])) if k not in an]
    print(dam("Nhãn (dùng trong  loc ):"))
    print(textwrap.fill("  " + "  ".join(parts), 100, subsequent_indent="  "))


def xuat_file(rows, duong_dan):
    ext = os.path.splitext(duong_dan)[1].lower()
    if ext == ".json":
        data = [dict(stt=r.stt, x=r.x_txt(), y=r.bd(), kieu=r.ten_kieu(), ton_tai=r.ton_tai, diem=r.loai_diem,
                     nhanh=r.nhanh, re=None if r.re != r.re else r.re, im=None if r.im != r.im else r.im,
                     nhan=sorted(tao_nhan(r)), loi=r.loi or None) for r in rows]
        with open(duong_dan, "w", encoding="utf-8") as fh:
            json.dump(data, fh, ensure_ascii=False, indent=1, default=str)
    elif ext == ".csv":
        with open(duong_dan, "w", encoding="utf-8-sig", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["stt", "x", "y", "kieu", "ton_tai", "diem", "nhanh", "re", "im", "nhan", "loi"])
            for r in rows:
                w.writerow([r.stt, r.x_txt(), r.bd(), r.ten_kieu(), r.ton_tai, r.loai_diem, r.nhanh,
                            r.re, r.im, " ".join(sorted(tao_nhan(r))), r.loi])
    else:
        with open(duong_dan, "w", encoding="utf-8") as fh:
            for r in rows:
                fh.write("%d\t%s\t%s\t%s\t%s\n" % (r.stt, r.x_txt(), r.bd(), r.ten_kieu(), r.ton_tai))
    return len(rows)


# ===========================================================================
#  15. TRỢ GIÚP
# ===========================================================================
HELP_TONG_QUAN = """
╔════════════════════════════════════════════════════════════════════════════╗
║   KHẢO SÁT HÀM / PHƯƠNG TRÌNH TRÊN LƯỚI  — HƯỚNG DẪN                        ║
╚════════════════════════════════════════════════════════════════════════════╝
 Quy trình:   nhập miền (start,end,step) → chọn phương trình (viết sẵn trong
 code) → chương trình tính → xem danh sách → lọc → min/max/cực trị/nghiệm.

 LỆNH CHÍNH  (gõ  help <tên>  để xem chi tiết)
   nhap                 nhập lại start / end / step
   dat start|end|step V đặt một giá trị  (vd  dat step 0.25 ;  dat start -inf)
   pt [tên|số|biểu thức] liệt kê / chọn / gõ phương trình mới ngay trong phiên
   chay                 tính lại
   ds [n|a:b|all|-n]    xem danh sách kết quả     (n / p : trang kế / trước)
   loc <biểu thức>      LỌC theo kiểu số, giá trị ...   (loc off để bỏ lọc)
   kieu                 thống kê các kiểu số xuất hiện (kể cả ERR, ∃ ∄)
   nhan [từ_khóa]       danh sách TẤT CẢ nhãn dùng trong bộ lọc
   min | max | minmax   giá trị nhỏ / lớn nhất  [y|re|im|abs|arg]
   cuctri               cực trị địa phương, điểm dừng chính xác, toàn cục
   nghiem               nghiệm thực + nghiệm phức
   gioihan <x0>         giới hạn tại x0 (hai phía; chấp nhận inf, -inf)
   tiemcan              tiệm cận đứng / ngang / xiên
   cauhinh [khóa giá_trị]  xem / đổi cấu hình (backend, che_do, dps, ...)
   xuat <file.csv|json|txt>  xuất danh sách (đang lọc)
   thuvien              xem thư viện đã cài
   vd                   ví dụ nhanh          help <chủ đề>  chi tiết
   thoat                kết thúc

 CHỦ ĐỀ HELP:  mien  pt  ham  hang  kieu  loc  phantich  cauhinh  backend  vidu
"""

HELP_MIEN = """
MIỀN  start / end / step
  • start, end có thể là: số (3, -2.5, 0,5 ), phân số (1/3), biểu thức (pi/2, sqrt(2)),
    hoặc  -inf  +inf  inf  ∞  -∞  oo.
  • Có ∞ thì lưới số học chỉ nằm trong "cửa sổ" ±W quanh gốc (mặc định W = 20,
    chỉnh bằng  cauhinh cua_so_vo_cuc 50 ).  Ngoài ra luôn có:
        - 1 dòng 'biên ∞' cho mỗi đầu vô cực = GIỚI HẠN của hàm tại ±∞
          (tính bằng sympy nếu được, nếu không bằng mpmath độ chính xác cao);
        - các điểm ±10^k  (k=2,3,4,6,9,12) để quan sát xu hướng tiệm cận
          (tắt bằng  cauhinh diem_tiem_can off ).
  • start > end → duyệt giảm dần.  step luôn hiểu là |step|.
  • Lưới được sinh bằng Fraction nên KHÔNG tích lũy sai số:  0, 0.1, 0.2, 0.3 chính xác.
"""

HELP_PT = """
PHƯƠNG TRÌNH
  Viết ở KHU VỰC NHẬP PHƯƠNG TRÌNH trong code (ngay đầu file), 2 cách:
     dang_ky_bieu_thuc("ten", "x**2 - 4x + 3", "mô tả")
     @dang_ky("ten")  def f(x): ...  return giá_trị  (hoặc [danh sách] nếu đa trị)
  rồi đặt  PHUONG_TRINH_HIEN_TAI = "ten".   Trong lúc chạy:  pt 5 ,  pt ten ,  pt x^2=2x+3.

  Cú pháp viết tự nhiên:   2x   2(x+1)   x^2   x**2   √x   ∛x   |x|   n!   π   ∞
                           (x+1)(x-1)   x^(1/3)   sin x  (cần ngoặc: sin(x))
  Dạng phương trình:       VT = VP   → khảo sát F(x) = VT − VP và tìm nghiệm
                           y = f(x) hoặc f(x) = ...  → chỉ lấy vế phải
  Hàm đa trị:              pm(sqrt(x))  → mỗi x cho 2 dòng (+ và −);  cac_gia_tri(a,b,c)
  Tùy khúc:                a if điều_kiện else b       (lồng nhau được)
  Giải tích số:            dao_ham(lambda t: t*sin(t), x)   tich_phan(lambda t: exp(-t*t), 0, x)
                           gioi_han(lambda t: sin(t)/t, x)  sigma(lambda k: 1/k**2, 1, x)
                           tich(f,a,b)  tong_vo_han(f,a)  lap(f,n,x0)  nghiem_so(f,x0)
  Biến:                    x (hoặc t, z, n nếu biểu thức chỉ có đúng 1 biến).
"""

HELP_HANG = """
HẰNG SỐ:  pi  e  tau  phi(tỉ lệ vàng)  i / j (đơn vị ảo)  inf  nan
          euler_gamma  catalan  glaisher  khinchin  apery
Số thập phân trong biểu thức (0.1) được hiểu CHÍNH XÁC là 1/10 (xem cauhinh hang_thap_phan_chinh_xac).
Phép chia số nguyên là chính xác:  1/3 là phân số 1/3,  4/2 là số nguyên 2.
"""

HELP_KIEU = """
KIỂU SỐ  (cột 'kiểu')                     CỘT ∃
  nguyên dương / nguyên âm / số 0          ∃   giá trị hữu hạn tồn tại
  phân số dương / âm  (hữu tỉ)             ∃∞  tồn tại trong tập mở rộng (±∞)
  vô tỉ  (hoặc 'vô tỉ?' = rất có thể)      ∄   không tồn tại (ERR hoặc NaN)
  thuần ảo / phức Gauss / phức hữu tỉ / phức
  +∞  -∞  ∞ phức   NaN   ERR (chia 0, ngoài miền, tràn số, ...)
  Dấu ≈ ở đầu: phân loại dựa vào dung sai (số thực dấu phẩy động), vd sin(π) ≈ số 0.
  Cột 'đặc điểm': nguyên tố, chính phương, Fibonacci, chẵn/lẻ, |z|=1, ...
  Gõ  nhan  để xem đầy đủ mọi nhãn dùng được trong bộ lọc.
  Chế độ số (cauhinh che_do):  thuc = chỉ số thực | tu_dong = lỗi miền thì sang phức | phuc = luôn phức.
"""

HELP_LOC = """
BỘ LỌC   loc <biểu thức>      (loc off để bỏ)
  Nhãn:     int  even  odd  prime  composite  square  cube  fib  frac  irrational
            real  complex  imag  gauss  unit  zero  pos  neg  inf  nan  err  exists
            (và bản tiếng Việt: nguyen chan le nguyen_to phan_so vo_ti phuc ao ... — gõ nhan)
  Biến:     x  y  re  im  mod  arg  kieu  nhanh  stt  diem  loi_msg
  Hàm:      abs round floor ceil sqrt sin cos log exp isclose isnan isinf isfinite gcd ...
  Toán tử:  and or not   hoặc  &  |  !  ~      so sánh  < <= > >= == !=   chuỗi -2<=x<=5
  Ví dụ:
     loc int and even              mọi số nguyên chẵn
     loc prime or square           nguyên tố hoặc chính phương
     loc complex and re>0          số phức phần thực dương
     loc not err                   bỏ các dòng ERR
     loc err                       chỉ xem các dòng lỗi
     loc kieu == 'vô tỉ'           theo tên kiểu
     loc -3<=x<=3 and y>0          theo miền x và giá trị y
     loc isclose(y, 1)             y gần 1
     loc frac and abs(y)<1         phân số có |y|<1
"""

HELP_PHANTICH = """
PHÂN TÍCH
  min / max [y|re|im|abs|arg]  giá trị nhỏ / lớn nhất trên lưới (so sánh chính xác bằng Fraction),
                               liệt kê mọi x đạt giá trị đó; báo cận sup/inf ở ∞ nếu có.
  cuctri     (1) cực trị rời rạc trên lưới, (2) tinh chỉnh liên tục (scipy/vàng) và nhận dạng giá trị
             (≈ π/2, 3/2 ...), (3) f'(x)=0 giải chính xác bằng sympy + xét f'' , (4) min/max toàn cục.
  nghiem     nghiệm thực (đổi dấu, tinh chỉnh) và TOÀN BỘ nghiệm phức (sympy / nroots / Newton phức).
  gioihan x0 giới hạn trái/phải/hai phía, nhận ra tiệm cận đứng và 'lỗ thủng'. x0 = inf, -inf được.
  tiemcan    tiệm cận đứng, ngang, xiên (y = a·x + b).
"""

HELP_CAUHINH = """
CẤU HÌNH (cauhinh <khóa> <giá trị>; gõ  cauhinh  để xem tất cả)
  backend py|mp|sym    py: int/Fraction/float | mp: mpmath độ chính xác cao | sym: sympy chính xác tuyệt đối
  che_do thuc|tu_dong|phuc
  dps 50               số chữ số (mp/sym)         dung_sai 1e-12   ngưỡng coi số thực là nguyên/0/phân số
  cua_so_vo_cuc 20     độ rộng lưới thay cho ∞   diem_tiem_can on|off
  so_chu_so 12   kich_thuoc_trang 40   cot_dac_diem on|off   mau on|off   tu_chay on|off
  log_mac_dinh e|10    log(x) một tham số là ln hay lg
"""

HELP_BACKEND = """
BACKEND
  py   nhanh nhất; số nguyên chính xác tuyệt đối, chia nguyên thành phân số chính xác, float khi cần;
       tràn số tự chuyển sang mpmath.  Phân loại số thực dùng dung sai (dấu ≈).
  mp   mọi phép toán bằng mpmath với 'dps' chữ số: giảm sai số làm tròn (sin(π)≈1e-50 thay vì 1e-16).
  sym  sympy: kết quả dạng chính xác (sqrt(2), pi/6, 1/2 + sqrt(3)*I/2), biết CHẮC chắn vô tỉ/hữu tỉ.
       Chậm hơn: nên dùng lưới nhỏ.
"""

HELP_VIDU = """
VÍ DỤ NHANH
  Đặt miền -5..5 bước 0.5, chọn hàm trùng phương, xem cực trị:
      nhap          (gõ  -5  5  0.5)
      pt bac4
      cuctri
  Tìm các số nguyên tố mà f(x) = x^2 + x + 41 cho ra (start=0, end=60, step=1):
      pt x^2+x+41
      loc prime
  Xem căn bậc hai trên toàn trục, lọc số phức:
      dat start -inf ; dat end inf ; pt sqrt(x) ; loc complex
  Hàm có tiệm cận:
      pt (x^2+1)/(x-2) ; chay ; tiemcan ; gioihan 2
  Đa thức bậc 5 và nghiệm phức:
      pt x^5 - x + 1 ; nghiem
"""

_HELP_CHU_DE = {"mien": HELP_MIEN, "pt": HELP_PT, "phuongtrinh": HELP_PT, "hang": HELP_HANG,
                "kieu": HELP_KIEU, "loc": HELP_LOC, "filter": HELP_LOC, "phantich": HELP_PHANTICH,
                "cauhinh": HELP_CAUHINH, "backend": HELP_BACKEND, "vidu": HELP_VIDU, "vd": HELP_VIDU}


def in_help(chu_de=""):
    cd = chu_de.strip().lower()
    if not cd:
        print(HELP_TONG_QUAN)
        return
    if cd in ("ham", "hàm", "functions"):
        ns = xay_ns(NgCanh("py", "tu_dong"))
        ten = sorted(k for k, v in ns.items() if callable(v) and not k.startswith("_") and k not in ("Fraction", "Decimal"))
        hang = [k for k, v in ns.items() if not callable(v) and not k.startswith("_") and not isinstance(v, type(math))]
        print(dam("HÀM CÓ SẴN (%d):" % len(ten)))
        print(textwrap.fill("  " + "  ".join(ten), 100, subsequent_indent="  "))
        print(dam("HẰNG SỐ:"), "  ".join(sorted(hang)))
        print(dam("MODULE dùng được:"), "math cmath numpy(np) scipy.special(sp) mpmath(mp) sympy(sy) statistics itertools fractions decimal")
        print(xam("  Chi tiết:  help hang | help pt"))
        return
    if cd in _HELP_CHU_DE:
        print(_HELP_CHU_DE[cd])
        return
    in_canh_bao("không có chủ đề '%s'. Các chủ đề: mien pt ham hang kieu loc phantich cauhinh backend vidu" % cd)


def in_bang_nhan(tu_khoa=""):
    tk = tu_khoa.strip().lower()
    print(dam("NHÃN DÙNG TRONG BỘ LỌC  (tên chuẩn : mô tả  | bí danh)"))
    for ten, (mt, bd) in BANG_NHAN.items():
        if tk and tk not in ten and tk not in mt.lower() and not any(tk in b.lower() for b in bd):
            continue
        print("  %-14s %s%s" % (ten, mt, xam("   | " + ", ".join(bd)) if bd else ""))
    print(xam("  Biến số học: x y re im mod arg kieu nhanh stt diem loi_msg  — dùng chung với so sánh, vd  loc prime and x>10"))


# ===========================================================================
#  16. PHIÊN LÀM VIỆC (REPL)
# ===========================================================================
class PhienLamViec:
    """Giữ trạng thái: miền, phương trình, kết quả, bộ lọc, trang đang xem."""

    TU_KHOA_TINH_LAI = {"backend", "che_do", "dps", "dung_sai", "max_mau", "log_mac_dinh", "chia_chinh_xac",
                        "hang_thap_phan_chinh_xac", "x_dang_phan_so", "can_bac_le_thuc", "cua_so_vo_cuc",
                        "diem_tiem_can", "muc_tiem_can"}

    def __init__(self):
        self.start = CFG.start_mac_dinh
        self.end = CFG.end_mac_dinh
        self.step = CFG.step_mac_dinh
        self.ten_pt = PHUONG_TRINH_HIEN_TAI if PHUONG_TRINH_HIEN_TAI in REGISTRY else next(iter(REGISTRY))
        self.pt_tuy_y = None             # biểu thức gõ trong phiên
        self.bt = None
        self.mien = None
        self.ds = None
        self.bo_loc = BoLoc("")
        self.xem = []
        self.trang = 0
        self.chay_duoc = False

    # ----------------------------------------------------------- tiện ích
    def pt_nguon(self):
        if self.pt_tuy_y is not None:
            return self.pt_tuy_y
        return REGISTRY[self.ten_pt].nguon()

    def ten_hien_thi(self):
        return "«%s»" % self.pt_tuy_y if self.pt_tuy_y is not None else self.ten_pt

    def hoi(self, loi_nhac, mac_dinh):
        try:
            s = input("%s [%s]: " % (loi_nhac, mac_dinh)).strip()
        except EOFError:
            raise
        return s if s else str(mac_dinh)

    # ----------------------------------------------------------- tính
    def dung_mien(self):
        self.mien = Mien(self.start, self.end, self.step)
        return self.mien

    def tinh(self, in_tieu_de=True):
        try:
            self.dung_mien()
        except LoiMien as ex:
            in_loi("miền không hợp lệ: %s" % ex)
            self.chay_duoc = False
            return False
        try:
            self.bt = BieuThuc(self.pt_nguon(), ten=self.ten_pt, backend=CFG.backend, che_do=CFG.che_do)
        except LoiBieuThuc as ex:
            in_loi("phương trình lỗi: %s" % ex)
            self.chay_duoc = False
            return False
        try:
            self.ds = chay(self.bt, self.mien)
        except LoiMien as ex:
            in_loi(str(ex))
            self.chay_duoc = False
            return False
        self.chay_duoc = True
        self.ap_dung_loc()
        if in_tieu_de:
            self.in_tom_tat()
        return True

    def in_tom_tat(self):
        print(dam("PT   : ") + self.bt.mo_ta() + xam("   [%s | %s]" % (CFG.backend, CFG.che_do)))
        print(dam("MIỀN : ") + self.mien.mo_ta())
        for cb in self.mien.canh_bao:
            in_canh_bao(cb)
        dem = collections.Counter(r.ton_tai for r in self.ds.rows)
        print(dam("KẾT QUẢ: ") + "%d dòng  (∃=%d  ∃∞=%d  ∄=%d)  trong %.3fs%s" % (
            len(self.ds.rows), dem.get("∃", 0), dem.get("∃∞", 0), dem.get("∄", 0), self.ds.thoi_gian,
            vang("  [bị ngắt giữa chừng]") if self.ds.bi_ngat else ""))
        if self.bo_loc:
            print(dam("LỌC  : ") + "%s  → %d dòng khớp" % (self.bo_loc.van_ban, len(self.xem)))

    def ap_dung_loc(self):
        self.xem = self.bo_loc.loc(self.ds.rows) if self.ds else []
        self.trang = 0

    def can_chay(self):
        if not self.chay_duoc or self.ds is None:
            in_canh_bao("chưa có kết quả. Gõ  chay  (hoặc  nhap ) trước.")
            return False
        return True

    # ----------------------------------------------------------- lệnh
    def l_nhap(self, _=""):
        try:
            print(xam("Nhập miền (Enter = giữ giá trị trong ngoặc). Hỗ trợ -inf, inf, ∞, pi/2, 1/3, 0,5 ..."))
            while True:
                s = self.hoi("start", self.start)
                e = self.hoi("end  ", self.end)
                h = self.hoi("step ", self.step)
                try:
                    Mien(s, e, h)
                except LoiMien as ex:
                    in_loi(str(ex))
                    continue
                break
        except EOFError:
            return
        self.start, self.end, self.step = s, e, h
        self.tinh()

    def l_dat(self, arg):
        p = arg.split(None, 1)
        if len(p) != 2 or p[0].lower() not in ("start", "end", "step"):
            in_loi("cú pháp:  dat start|end|step <giá trị>   (vd  dat start -inf)")
            return
        k, v = p[0].lower(), p[1].strip()
        try:
            doc_gia_tri(v)
        except LoiMien as ex:
            in_loi(str(ex))
            return
        cu = dict(start=self.start, end=self.end, step=self.step)
        cu[k] = v
        try:
            Mien(cu["start"], cu["end"], cu["step"])      # kiểm tra trước khi nhận
        except LoiMien as ex:
            in_loi("không nhận %s = %s: %s" % (k, v, ex))
            return
        setattr(self, k, v)
        if CFG.tu_chay:
            self.tinh()
        else:
            in_ok("đã đặt %s = %s (gõ  chay  để tính)" % (k, v))

    def l_mien(self, _=""):
        try:
            print(self.dung_mien().mo_ta())
        except LoiMien as ex:
            in_loi(str(ex))

    def l_pt(self, arg):
        arg = arg.strip()
        ds_ten = list(REGISTRY.keys())
        if not arg:
            print(dam("Phương trình đã đăng ký  (* = đang dùng):"))
            for i, ten in enumerate(ds_ten, 1):
                pt = REGISTRY[ten]
                danh_dau = "*" if (ten == self.ten_pt and self.pt_tuy_y is None) else " "
                print(" %s%3d  %-14s %-44s %s" % (danh_dau, i, ten, cat_ngan(pt.hien_thi(), 44), xam(pt.mo_ta)))
            if self.pt_tuy_y is not None:
                print("  * đang dùng biểu thức tùy ý:", self.pt_tuy_y)
            print(xam("  Chọn:  pt <số|tên>     Gõ mới:  pt x^2-4x+3     (hoặc  pt moi <biểu thức>)"))
            return
        if arg.lower().startswith("moi "):
            arg = arg[4:].strip()
            chon = None
        else:
            chon = None
            if arg.isdigit() and 1 <= int(arg) <= len(ds_ten):
                chon = ds_ten[int(arg) - 1]
            elif arg in REGISTRY:
                chon = arg
        if chon is not None:
            self.ten_pt, self.pt_tuy_y = chon, None
        else:
            try:
                BieuThuc(arg, backend="py", che_do=CFG.che_do)      # kiểm tra trước
            except LoiBieuThuc as ex:
                in_loi(str(ex))
                return
            self.pt_tuy_y = arg
        if CFG.tu_chay:
            self.tinh()

    def l_chay(self, _=""):
        self.tinh()

    def l_ds(self, arg):
        if not self.can_chay():
            return
        n = len(self.xem)
        if n == 0:
            print(xam("(không có dòng nào%s)" % (" khớp bộ lọc" if self.bo_loc else "")))
            return
        arg = arg.strip().lower()
        P = max(1, CFG.kich_thuoc_trang)
        if arg in ("", "dau", "trang1"):
            self.trang = 0
            lo, hi = 0, min(n, P)
        elif arg in ("all", "tatca", "het"):
            lo, hi = 0, n
        elif arg in ("n", "next", "tiep"):
            self.trang = min(self.trang + 1, (n - 1) // P)
            lo, hi = self.trang * P, min(n, (self.trang + 1) * P)
        elif arg in ("p", "prev", "truoc"):
            self.trang = max(self.trang - 1, 0)
            lo, hi = self.trang * P, min(n, (self.trang + 1) * P)
        elif re.fullmatch(r"-\d+", arg):
            lo, hi = max(0, n + int(arg)), n
        elif re.fullmatch(r"\d+", arg):
            lo, hi = 0, min(n, int(arg))
        elif re.fullmatch(r"\d*:\d*", arg):
            a, b = arg.split(":")
            lo = max(0, int(a) - 1) if a else 0
            hi = min(n, int(b)) if b else n
        else:
            in_loi("ds [n | a:b | all | -n | next | prev]")
            return
        in_bang(self.xem[lo:hi])
        print(xam("— hiển thị %d–%d / %d dòng%s —" % (lo + 1, hi, n, "  (n: trang sau, p: trang trước)" if n > P else "")))

    def l_loc(self, arg):
        if not self.can_chay():
            return
        if not arg.strip():
            print("bộ lọc hiện tại:", self.bo_loc.van_ban or "(không)")
            return
        try:
            bl = BoLoc(arg)
        except LoiBoLoc as ex:
            in_loi(str(ex))
            return
        self.bo_loc = bl
        self.ap_dung_loc()
        if bl:
            print(dam("LỌC: ") + "%s  → %d / %d dòng khớp" % (bl.van_ban, len(self.xem), len(self.ds.rows)))
            self.l_ds("")
        else:
            in_ok("đã bỏ bộ lọc (%d dòng)" % len(self.xem))

    def l_kieu(self, _=""):
        if self.can_chay():
            thong_ke(self.xem if self.bo_loc else self.ds.rows)

    def l_nhan(self, arg):
        in_bang_nhan(arg)

    def _phan_tich_tren(self):
        """Phân tích dùng toàn bộ kết quả hoặc phần đang lọc."""
        if not self.can_chay():
            return None
        if not self.bo_loc:
            return self.ds
        sub = DanhSach(self.ds.bt, self.ds.mien)
        sub.rows = list(self.xem)
        return sub

    def l_min(self, arg, che="min"):
        ds = self._phan_tich_tren()
        if ds is not None:
            lenh_minmax(ds, che, arg.strip().lower() or "auto")

    def l_max(self, arg):
        self.l_min(arg, "max")

    def l_minmax(self, arg):
        self.l_min(arg, "both")

    def l_cuctri(self, arg):
        if self.can_chay():
            lenh_cuctri(self.ds, arg.strip().lower() or "auto")

    def l_nghiem(self, _=""):
        if self.can_chay():
            lenh_nghiem(self.ds)

    def l_gioihan(self, arg):
        if not self.can_chay():
            return
        if not arg.strip():
            in_loi("gioihan <x0>   vd  gioihan 0 ;  gioihan inf ;  gioihan 1/3")
            return
        lenh_gioihan(self.ds, arg.strip())

    def l_tiemcan(self, _=""):
        if self.can_chay():
            lenh_tiemcan(self.ds)

    def l_thongke(self, _=""):
        self.l_kieu()

    def l_cauhinh(self, arg):
        p = arg.split(None, 1)
        truong = {f.name: f for f in dataclasses.fields(CauHinh)}
        if not p:
            print(dam("CẤU HÌNH hiện tại:"))
            for ten in truong:
                print("  %-26s = %r" % (ten, getattr(CFG, ten)))
            return
        k = p[0]
        if k not in truong:
            g = difflib.get_close_matches(k, list(truong), n=3)
            in_loi("không có khóa '%s'%s" % (k, " — ý bạn là: " + ", ".join(g) if g else ""))
            return
        if len(p) == 1:
            print("%s = %r" % (k, getattr(CFG, k)))
            return
        v = p[1].strip()
        cu = getattr(CFG, k)
        try:
            if isinstance(cu, bool):
                if v.lower() in ("1", "on", "true", "bat", "bật", "yes", "co", "có"):
                    moi = True
                elif v.lower() in ("0", "off", "false", "tat", "tắt", "no", "khong", "không"):
                    moi = False
                else:
                    raise ValueError("cần on/off")
            elif isinstance(cu, int):
                moi = int(v)
            elif isinstance(cu, float):
                moi = float(v)
            elif isinstance(cu, tuple):
                moi = tuple(int(t) for t in re.split(r"[,\s]+", v.strip("()[] ")) if t)
            else:
                moi = v
            if k == "backend" and moi not in ("py", "mp", "sym"):
                raise ValueError("backend ∈ {py, mp, sym}")
            if k == "che_do" and moi not in ("thuc", "tu_dong", "phuc"):
                raise ValueError("che_do ∈ {thuc, tu_dong, phuc}")
            if k == "log_mac_dinh" and moi not in ("e", "10"):
                raise ValueError("log_mac_dinh ∈ {e, 10}")
            if k == "backend" and moi == "mp" and mp is None:
                raise ValueError("thiếu thư viện mpmath")
            if k == "backend" and moi == "sym" and sy is None:
                raise ValueError("thiếu thư viện sympy")
        except ValueError as ex:
            in_loi("giá trị không hợp lệ: %s" % ex)
            return
        setattr(CFG, k, moi)
        in_ok("%s = %r" % (k, moi))
        if k in self.TU_KHOA_TINH_LAI and CFG.tu_chay and self.chay_duoc:
            self.tinh()

    def l_xuat(self, arg):
        if not self.can_chay():
            return
        if not arg.strip():
            in_loi("xuat <tên_file>.csv | .json | .txt")
            return
        try:
            n = xuat_file(self.xem if self.bo_loc else self.ds.rows, arg.strip())
            in_ok("đã ghi %d dòng vào %s" % (n, arg.strip()))
        except OSError as ex:
            in_loi("không ghi được file: %s" % ex)

    def l_thuvien(self, _=""):
        def v(m, ten):
            return "%-12s %s" % (ten, xanh_la("v" + str(getattr(m, "__version__", "?"))) if m is not None else do_("chưa cài"))
        print(dam("Thư viện:"))
        for m, t in ((np, "numpy"), (sp_special, "scipy"), (mp, "mpmath"), (sy, "sympy")):
            print("  " + v(m, t))
        print("  Python %s" % sys.version.split()[0])
        print(xam("  Thiếu mpmath → hàm đặc biệt/giới hạn số kém;  thiếu sympy → không có giới hạn/nghiệm chính xác."))

    def l_vd(self, _=""):
        in_help("vidu")

    def l_help(self, arg):
        in_help(arg)

    TABLE = {
        "help": "l_help", "h": "l_help", "?": "l_help", "huongdan": "l_help", "hd": "l_help",
        "nhap": "l_nhap", "input": "l_nhap", "dat": "l_dat", "set": "l_dat", "mien": "l_mien",
        "pt": "l_pt", "phuongtrinh": "l_pt", "eq": "l_pt",
        "chay": "l_chay", "run": "l_chay", "tinh": "l_chay",
        "ds": "l_ds", "show": "l_ds", "list": "l_ds", "xem": "l_ds",
        "loc": "l_loc", "filter": "l_loc",
        "kieu": "l_kieu", "types": "l_kieu", "thongke": "l_thongke", "stats": "l_thongke",
        "nhan": "l_nhan", "tags": "l_nhan",
        "min": "l_min", "max": "l_max", "minmax": "l_minmax",
        "cuctri": "l_cuctri", "extrema": "l_cuctri", "ct": "l_cuctri",
        "nghiem": "l_nghiem", "roots": "l_nghiem",
        "gioihan": "l_gioihan", "limit": "l_gioihan", "lim": "l_gioihan",
        "tiemcan": "l_tiemcan", "asymptote": "l_tiemcan",
        "cauhinh": "l_cauhinh", "config": "l_cauhinh", "cfg": "l_cauhinh",
        "xuat": "l_xuat", "export": "l_xuat", "thuvien": "l_thuvien", "libs": "l_thuvien", "vd": "l_vd",
    }

    def thuc_thi(self, dong):
        """Chạy một dòng lệnh. Trả về False nếu cần thoát."""
        dong = dong.strip()
        if not dong or dong.startswith("#"):
            return True
        if dong.lower() in ("thoat", "exit", "quit", "q", "bye", "thoát"):
            return False
        if dong.lower() in ("n", "p"):
            self.l_ds("next" if dong.lower() == "n" else "prev")
            return True
        for sep in (";",):
            if sep in dong and not dong.lower().startswith(("pt", "loc", "filter", "eq")):
                for phan in dong.split(sep):
                    if not self.thuc_thi(phan):
                        return False
                return True
        p = dong.split(None, 1)
        lenh = p[0].lower()
        arg = p[1] if len(p) > 1 else ""
        ten = self.TABLE.get(lenh)
        if ten is None:
            g = difflib.get_close_matches(lenh, list(self.TABLE), n=3, cutoff=0.6)
            in_loi("lệnh '%s' không có%s. Gõ  help  để xem hướng dẫn." % (lenh, " — ý bạn là: " + ", ".join(g) if g else ""))
            return True
        try:
            getattr(self, ten)(arg)
        except KeyboardInterrupt:
            print(vang("\n(đã ngắt)"))
        except Exception as ex:  # noqa
            in_loi("lỗi không mong muốn: %s: %s" % (type(ex).__name__, ex))
            if os.environ.get("KHAO_SAT_DEBUG"):
                traceback.print_exc()
        return True

    def vong_lap(self):
        try:
            import readline  # noqa: F401
        except Exception:
            pass
        while True:
            try:
                dong = input(dam("»") + " ")
            except EOFError:
                print()
                return
            except KeyboardInterrupt:
                print()
                continue
            if not self.thuc_thi(dong):
                return


# ===========================================================================
#  17. MAIN
# ===========================================================================
def banner():
    print(dam("═" * 78))
    print(dam("  KHẢO SÁT HÀM / PHƯƠNG TRÌNH TRÊN LƯỚI   v%s") % PHIEN_BAN + xam("      gõ  help  để xem hướng dẫn"))
    thieu = [t for m, t in ((mp, "mpmath"), (sy, "sympy"), (np, "numpy")) if m is None]
    if thieu:
        print(vang("  ! chưa cài: %s — một số tính năng bị giảm (gõ  thuvien )" % ", ".join(thieu)))
    print(dam("═" * 78))


def main(argv=None):
    ap = argparse.ArgumentParser(description="Khảo sát hàm / phương trình trên lưới giá trị.")
    ap.add_argument("--start")
    ap.add_argument("--end")
    ap.add_argument("--step")
    ap.add_argument("--pt", help="tên phương trình đã đăng ký, số thứ tự, hoặc biểu thức")
    ap.add_argument("--backend", choices=("py", "mp", "sym"))
    ap.add_argument("--che-do", dest="che_do", choices=("thuc", "tu_dong", "phuc"))
    ap.add_argument("--dps", type=int)
    ap.add_argument("--loc", help="biểu thức lọc")
    ap.add_argument("--lenh", nargs="*", help="chạy các lệnh rồi thoát, vd --lenh 'ds all' kieu cuctri")
    ap.add_argument("--khong-nhap", action="store_true", help="không hỏi start/end/step, dùng mặc định / tham số")
    ap.add_argument("--khong-mau", action="store_true")
    a = ap.parse_args(argv)

    if a.khong_mau:
        CFG.mau = False
    if a.backend:
        CFG.backend = a.backend
    if a.che_do:
        CFG.che_do = a.che_do
    if a.dps:
        CFG.dps = a.dps

    ph = PhienLamViec()
    if a.start is not None:
        ph.start = a.start
    if a.end is not None:
        ph.end = a.end
    if a.step is not None:
        ph.step = a.step
    non_tt = a.lenh is not None or a.khong_nhap or a.start is not None
    banner()
    if a.pt:
        ds_ten = list(REGISTRY)
        if a.pt in REGISTRY:
            ph.ten_pt = a.pt
        elif a.pt.isdigit() and 1 <= int(a.pt) <= len(ds_ten):
            ph.ten_pt = ds_ten[int(a.pt) - 1]
        else:
            ph.pt_tuy_y = a.pt
    if a.loc:
        try:
            ph.bo_loc = BoLoc(a.loc)
        except LoiBoLoc as ex:
            in_loi(str(ex))
            return 2
    if non_tt:
        if not ph.tinh():
            return 1
        if a.lenh is None:
            ph.l_ds("")
        else:
            for lenh in a.lenh:
                print(xam("» " + lenh))
                if not ph.thuc_thi(lenh):
                    break
        return 0
    # tương tác
    print("PT hiện tại: %s   — gõ  pt  để xem/đổi." % dam(ph.ten_hien_thi()))
    ph.l_nhap()
    if not ph.chay_duoc and ph.ds is None:
        pass
    else:
        ph.l_ds("")
    ph.vong_lap()
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        print()
        sys.exit(130)
