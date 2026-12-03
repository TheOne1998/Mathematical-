#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
==============================================================================
  KHẢO SÁT HÀM / PHƯƠNG TRÌNH TRÊN LƯỚI GIÁ TRỊ   —   ham_khao_sat.py
==============================================================================

  Nhập  start, end, step  (hỗ trợ -∞ và +∞)  ->  tính HÀM / PHƯƠNG TRÌNH /
  BẤT PHƯƠNG TRÌNH viết sẵn trong code (hoặc gõ ngay khi chạy)  ->  danh sách
  kết quả có PHÂN LOẠI KIỂU SỐ rất đầy đủ (nguyên, phân số, vô tỉ, phức, thuần
  ảo, Gauss, nguyên tố & các loại nguyên tố, chính phương, Fibonacci, ±∞, NaN,
  ERR ...), cột tồn tại ∃/∄ và cột thỏa ✓/✗  ->  LỌC theo mọi kiểu số  ->
  min / max / cực trị / nghiệm (cả phức) / TẬP NGHIỆM bpt / giới hạn / tiệm cận.

  MÀN HÌNH THÍCH ỨNG: luồng nền theo dõi số cột/hàng terminal (SIGWINCH); bảng tự bớt cột /
  xuống dòng / chuyển dạng thẻ; bảng biến thiên tự chia khối; mọi dòng dài tự bọc. Lệnh manhinh, ve.

  MỚI Ở v3.0:  bất phương trình (bpt, hệ and/or, a<f<b) · hơn 100 nhãn kiểu số
  · lệnh chitiet · help viết lại (batdau, bang, bbt, kieu ...).  Gõ  help  hoặc  batdau.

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
import shutil
import signal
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
    import pandas as pd
except Exception:  # noqa
    pd = None
try:
    import mpmath as mp
except Exception:  # noqa
    mp = None
try:
    import sympy as sy
except Exception:  # noqa
    sy = None

PHIEN_BAN = "3.0"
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
    kich_thuoc_trang: int = 40     # số dòng mỗi trang (khi trang_tu_dong = off)
    trang_tu_dong: bool = True     # số dòng mỗi trang tự theo chiều cao cửa sổ
    rong_man_hinh: int = 0         # 0 = tự đo theo terminal ; >0 = ép cứng số cột (vd 80)
    hang_man_hinh: int = 0         # 0 = tự đo ; >0 = ép cứng số hàng
    rong_khong_tty: int = 110      # số cột dùng khi đầu ra không phải terminal (pipe / file)
    an_toan: bool = True           # CHẶN biểu thức nguy hiểm (module, thuộc tính, vòng lặp...). Chỉ tắt khi biểu thức do CHÍNH BẠN viết
    thoi_gian_chay_toi_da: float = 600.0   # giây tối đa cho cả lần chạy lưới (0 = không giới hạn)
    rong_toi_da: int = 240         # không vẽ rộng hơn mức này
    theo_doi_man_hinh: bool = True # bật luồng nền theo dõi kích thước cửa sổ
    tu_ve_lai: bool = False        # tự vẽ lại bảng vừa xem khi cửa sổ đổi kích thước
    cot_dac_diem: bool = True      # in thêm cột "đặc điểm" (nguyên tố, chính phương, ...)
    dung_pandas: bool = True       # dùng pandas để in bảng / thống kê / xuất file (tự tắt nếu chưa cài pandas)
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


# ---- BẤT PHƯƠNG TRÌNH (bpt): dùng < <= > >= != ; chuỗi a<f<b ; hệ  and / or / not  (hoặc  và / hoặc) ----
dang_ky_bieu_thuc("bpt_bac2", "x^2 - 4x + 3 > 0", "BPT bậc 2: nghiệm (-∞; 1) ∪ (3; +∞)")
dang_ky_bieu_thuc("bpt_chuoi", "1 < x^2 <= 9", "BPT kép: [-3; -1) ∪ (1; 3]  (gõ lệnh bpt để xem tập nghiệm)")
dang_ky_bieu_thuc("bpt_tuyet_doi", "|x - 1| < 2", "Giá trị tuyệt đối: (-1; 3)")
dang_ky_bieu_thuc("bpt_phan_thuc", "(x - 1)/(x + 2) <= 0", "BPT phân thức: (-2; 1]")
dang_ky_bieu_thuc("bpt_can", "sqrt(x + 1) >= x - 1", "BPT chứa căn: [-1; 3]")
dang_ky_bieu_thuc("bpt_he", "x^2 - 1 >= 0 and x < 3", "Hệ: x ≤ -1 hoặc 1 ≤ x < 3")
dang_ky_bieu_thuc("bpt_hoac", "x < -2 or x^2 > 9", "Hoặc: x < -2 hoặc |x| > 3")
dang_ky_bieu_thuc("bpt_log", "lg(x - 1) >= 1", "BPT logarit: [11; +∞)")
dang_ky_bieu_thuc("bpt_mu", "2^x > x^2", "BPT mũ: không giải được bằng công thức, xem theo lưới")
dang_ky_bieu_thuc("bpt_luong_giac", "sin(x) > 1/2", "BPT lượng giác: nghiệm theo chu kỳ")
dang_ky_bieu_thuc("bpt_khac", "x^2 != 4", "x khác ±2")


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
    """Cắt chuỗi theo ĐỘ RỘNG hiển thị (ký tự CJK/emoji rộng 2 cột; ký tự tổ hợp rộng 0) rồi thêm …"""
    return cat_theo_rong(s, w)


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
#  3b. MÀN HÌNH THÍCH ỨNG  (độ rộng terminal, luồng theo dõi, bố cục bảng, bọc dòng)
# ===========================================================================
# Ghi chú lịch sử: thẻ đục lỗ IBM/ENIAC có đúng 80 cột, nên terminal đời đầu cũng 80 ký tự/dòng
# và đến nay vẫn là "chuẩn". Mỗi máy / cửa sổ có số cột riêng -> mọi thứ in ra đều phải co giãn.
_ANSI = re.compile(r"\x1b\[[0-9;]*m")


class ManHinh:
    """
    Theo dõi kích thước terminal bằng MỘT LUỒNG NỀN (song song với luồng chính):
      * thăm dò mỗi 0.25s và tức thì khi nhận SIGWINCH (Unix) ;
      * khi kích thước đổi: tính lại số cột, số bit/dòng và TÍNH SẴN bố cục bảng vừa vẽ
        cho kích thước mới -> lệnh  ve  vẽ lại gần như tức thì;
      * không tạo được luồng (Termux / giới hạn tài nguyên) thì tự đọc kích thước theo yêu cầu.
    """

    def __init__(self):
        self._khoa = threading.RLock()
        self._su_kien = threading.Event()
        self._dung = False
        self._luong = None
        self.cot, self.hang = 80, 24
        self.phien_ban = 0
        self.so_lan_doi = 0
        self.da_doi = False
        self.tinh_san = None          # hàm(cột) -> bố cục, do bảng vừa vẽ đăng ký
        self.ket_qua_san = {}         # {cột: bố cục đã tính sẵn bởi luồng nền}
        self.lam_moi(khoi_dau=True)

    # ------------------------------------------------------------ đo
    @staticmethod
    def _do_that():
        for f in (getattr(sys, "__stdout__", None), getattr(sys, "__stderr__", None), getattr(sys, "__stdin__", None)):
            try:
                sz = os.get_terminal_size(f.fileno())
                if sz.columns > 0:
                    return sz.columns, sz.lines, True
            except (OSError, ValueError, AttributeError):
                continue
        try:
            sz = shutil.get_terminal_size((CFG.rong_khong_tty, 30))
            return sz.columns, sz.lines, False
        except Exception:  # noqa
            return CFG.rong_khong_tty, 30, False

    def lam_moi(self, khoi_dau=False):
        c, h, _ = self._do_that()
        if CFG.rong_man_hinh > 0:
            c = CFG.rong_man_hinh
        if CFG.hang_man_hinh > 0:
            h = CFG.hang_man_hinh
        c = max(20, min(c, CFG.rong_toi_da))
        h = max(8, h)
        with self._khoa:
            if (c, h) != (self.cot, self.hang):
                self.cot, self.hang = c, h
                if not khoi_dau:
                    self.phien_ban += 1
                    self.so_lan_doi += 1
                    self.da_doi = True
                    self.ket_qua_san.clear()
                    fn = self.tinh_san
                    if fn is not None:                      # tính sẵn bố cục cho kích thước mới (luồng nền)
                        try:
                            self.ket_qua_san[c] = fn(c)
                        except Exception:  # noqa
                            pass
                return True
        return False

    # ------------------------------------------------------------ luồng nền
    def _vong(self):
        while not self._dung:
            self._su_kien.wait(0.25)
            self._su_kien.clear()
            try:
                self.lam_moi()
            except Exception:  # noqa
                pass

    def bat_dau(self):
        if not CFG.theo_doi_man_hinh or self.dang_chay():
            return False
        try:
            if hasattr(signal, "SIGWINCH"):
                signal.signal(signal.SIGWINCH, lambda *a: self._su_kien.set())
        except (ValueError, OSError):
            pass
        try:
            self._dung = False
            self._luong = threading.Thread(target=self._vong, name="theo-doi-man-hinh", daemon=True)
            self._luong.start()
            return True
        except RuntimeError:
            self._luong = None
            return False

    def dung(self):
        self._dung = True
        self._su_kien.set()

    def dang_chay(self):
        return self._luong is not None and self._luong.is_alive()

    # ------------------------------------------------------------ truy vấn
    def rong(self):
        if not self.dang_chay():
            self.lam_moi()
        return self.cot

    def cao(self):
        if not self.dang_chay():
            self.lam_moi()
        return self.hang

    def bit_moi_dong(self):
        return self.rong() * 8

    def che_do(self):
        c = self.rong()
        if c <= 40:
            return "rất hẹp (dạng thẻ)"
        if c < 80:
            return "hẹp"
        if c < 100:
            return "chuẩn 80 cột (thẻ đục lỗ IBM)"
        if c < 160:
            return "rộng"
        return "siêu rộng"

    def dang_ky_tinh_san(self, fn):
        self.tinh_san = fn


MAN_HINH = ManHinh()


def rong_man_hinh():
    return MAN_HINH.rong()


def trang_dong():
    """Số dòng dữ liệu mỗi trang: tự theo chiều cao cửa sổ (hoặc cauhinh kich_thuoc_trang)."""
    if CFG.trang_tu_dong:
        return max(5, MAN_HINH.cao() - 7)
    return max(1, CFG.kich_thuoc_trang)


def cat_theo_rong(s, w):
    """Cắt chuỗi (không mã màu) theo ĐỘ RỘNG hiển thị, thêm … nếu bị cắt."""
    if do_rong_hien_thi(s) <= w:
        return s
    if w <= 1:
        return "…"[:w]
    out, d = [], 0
    for ch in s:
        cw = 0 if unicodedata_combining(ch) else (2 if _la_rong(ch) else 1)
        if d + cw > w - 1:
            break
        out.append(ch)
        d += cw
    return "".join(out) + "…"


def boc_chu(s, w, toi_da=None):
    """Bọc chuỗi (không mã màu) thành các dòng rộng ≤ w theo độ rộng hiển thị."""
    w = max(1, w)
    dong, hien = [], ""
    for tu in re.split(r"(\s+)", s):
        if not tu:
            continue
        if do_rong_hien_thi(hien + tu) <= w:
            hien += tu
            continue
        if hien.strip():
            dong.append(hien.rstrip())
            hien = ""
        tu = tu.lstrip()
        while do_rong_hien_thi(tu) > w:                       # từ dài hơn cả dòng: chẻ theo ký tự
            c = cat_theo_rong(tu, w + 1)
            c = c[:-1] if c.endswith("…") else c
            dong.append(c)
            tu = tu[len(c):]
        hien = tu
    if hien.strip() or not dong:
        dong.append(hien.rstrip())
    if toi_da and len(dong) > toi_da:
        dong = dong[:toi_da]
        dong[-1] = cat_theo_rong(dong[-1] + "…" * 2, w)
    return dong


def boc_dong(dong, W):
    """Bọc MỘT dòng đã có mã màu: giữ thụt lề, treo lề sau 'nhãn =' / gạch đầu dòng, giữ màu qua dòng mới."""
    plain = _ANSI.sub("", dong)
    if do_rong_hien_thi(plain) <= W:
        return [dong]
    tron = plain.strip()
    if tron and set(tron) <= set("╔╗╚╝═"):                     # viền khung
        return [tron[0] + tron[1] * max(0, W - 2) + tron[-1]]
    if tron and set(tron) <= set("─┼═━┄ "):                    # kẻ ngang
        return [plain[:W]]
    if tron.startswith("║") and tron.endswith("║"):             # dòng trong khung
        trong = tron.strip("║").strip()
        kq = []
        for d in boc_chu(trong, W - 4):
            kq.append("║ " + can_le(d, W - 4) + " ║")
        return kq
    if any(k in plain for k in ("│", "┼", "║")):                # dòng bảng: do bộ cục bảng lo
        return [dong]
    lead = len(plain) - len(plain.lstrip(" "))
    treo = lead
    m = re.match(r"^(\s*(?:[•\-*►▌→▲▼‖○~✓✗!]|\d+[.)])\s+|\s*[^\s=:│]{1,26}(?:\s[^\s=:│]{1,18})?\s*[=:]\s+)", plain)
    if m:
        treo = min(len(m.group(0)), max(lead, W // 2))
    treo = min(treo, max(0, W // 2))
    tien_to = re.match(r"^((?:\x1b\[[0-9;]*m|\s)*)", dong).group(1)       # thụt lề (có thể kèm mã màu) giữ nguyên
    tokens = re.split(r"(\s+)", dong[len(tien_to):])
    kq, hien, rong_h, mau_dang = [], tien_to, lead, ""

    def khoa_mau(txt, mau_dau):
        mau = mau_dau
        for m_ in re.finditer(r"\x1b\[([0-9;]*)m", txt):
            mau = "" if m_.group(1) in ("", "0") else "\x1b[%sm" % m_.group(1)
        return mau

    def dong_xong():
        nonlocal hien, rong_h, mau_dang
        mau_cuoi = khoa_mau(hien, mau_dang)
        kq.append(hien.rstrip() + ("\x1b[0m" if mau_cuoi else ""))
        mau_dang = mau_cuoi
        hien = " " * treo + mau_dang
        rong_h = treo
    for tu in tokens:
        if not tu:
            continue
        rw = do_rong_hien_thi(tu)
        if tu.isspace():
            if rong_h + rw <= W:
                if hien.strip():
                    hien += tu
                    rong_h += rw
            elif hien.strip():
                dong_xong()
            continue
        if rong_h + rw > W and hien.strip():
            dong_xong()
        while rw > W - treo and W - treo > 4:                  # từ dài quá dòng
            c = cat_theo_rong(_ANSI.sub("", tu), W - rong_h + 1)
            c = c[:-1] if c.endswith("…") else c
            if not c:
                break
            hien += c
            dong_xong()
            tu = _ANSI.sub("", tu)[len(c):]
            rw = do_rong_hien_thi(tu)
        hien += tu
        rong_h += rw
    if hien.strip():
        mau_cuoi = khoa_mau(hien, mau_dang)
        kq.append(hien.rstrip() + ("\x1b[0m" if mau_cuoi and not hien.rstrip().endswith("\x1b[0m") else ""))
    return kq or [dong]


class _BocStdout(io.TextIOBase):
    """Bọc stdout: mỗi dòng dài hơn cửa sổ được tự động xuống dòng đẹp (bảng đã tự co giãn nên bỏ qua)."""

    def __init__(self, goc):
        self.goc = goc
        self.dem = ""

    def write(self, s):
        if not s:
            return 0
        self.dem += s
        while "\n" in self.dem:
            dong, self.dem = self.dem.split("\n", 1)
            try:
                for d in boc_dong(dong, MAN_HINH.rong()):
                    self.goc.write(d + "\n")
            except Exception:  # noqa
                self.goc.write(dong + "\n")
        return len(s)

    def flush(self):
        if self.dem:
            self.goc.write(self.dem)
            self.dem = ""
        self.goc.flush()

    def isatty(self):
        return self.goc.isatty()

    def fileno(self):
        return self.goc.fileno()

    @property
    def encoding(self):
        return getattr(self.goc, "encoding", "utf-8")


@contextlib.contextmanager
def boc_stdout():
    """Trong khối này mọi print() tự bọc theo độ rộng cửa sổ."""
    cu = sys.stdout
    if isinstance(cu, _BocStdout):
        yield
        return
    w = _BocStdout(cu)
    sys.stdout = w
    try:
        yield
    finally:
        try:
            w.flush()
        finally:
            sys.stdout = cu


@contextlib.contextmanager
def khong_boc():
    """Tạm bỏ lớp bọc (để input() dùng readline bình thường)."""
    cu = sys.stdout
    if isinstance(cu, _BocStdout):
        cu.flush()
        sys.stdout = cu.goc
        try:
            yield
        finally:
            sys.stdout = cu
    else:
        yield


def ke_ngang(ky="─", toi_da=None):
    w = rong_man_hinh()
    return ky * (min(w, toi_da) if toi_da else w)


# ---------------------------------------------------------------------------
#  bảng thích ứng
# ---------------------------------------------------------------------------
_UU_TIEN = {"#": 100, "x": 99, "y = f(x)": 98, "kiểu": 80, "thỏa": 75, "∃": 70, "điểm": 50, "đặc điểm": 30}
_MIN_W = {"y = f(x)": 10, "đặc điểm": 8, "kiểu": 8, "x": 4, "điểm": 6, "ý nghĩa": 12, "biểu đồ": 4, "nhãn": 10}
_CO_GIAN = {"y = f(x)", "đặc điểm", "kiểu", "x", "điểm", "ý nghĩa", "biểu đồ", "nhãn"}
_BOC_O = {"y = f(x)", "ý nghĩa", "đặc điểm", "kiểu"}


def tinh_bo_cuc_bang(ten_cot, nat, W, uu, minw):
    """
    Chọn cột hiển thị + độ rộng từng cột để vừa W ký tự. Thứ tự:
      (1) co nhẹ các cột co giãn (tối đa còn 75% độ rộng tự nhiên),
      (2) bỏ cột ưu tiên thấp nhất rồi thử lại,
      (3) khi không còn cột nào bỏ được: co hết cỡ (tới mức tối thiểu),
      (4) vẫn không vừa -> trả None (chuyển dạng thẻ).
    """
    sep = 3
    giu = list(ten_cot)

    def co(rong, san):
        def tong():
            return sum(rong[c] for c in giu) + sep * (len(giu) - 1)
        while tong() > W:
            ung = [c for c in giu if c in _CO_GIAN and rong[c] > san(c)]
            if not ung:
                break
            c = max(ung, key=lambda k: rong[k] - san(k))
            rong[c] -= 1
        return tong() <= W
    while True:
        rong = dict(nat)
        if co(rong, lambda c: max(minw.get(c, 6), -(-nat[c] * 3 // 4))):
            return giu, rong
        bo_duoc = [c for c in giu if uu.get(c, 50) < 90]
        if bo_duoc:
            giu.remove(min(bo_duoc, key=lambda c: uu.get(c, 50)))
            continue
        if co(rong, lambda c: minw.get(c, 6)):
            return giu, rong
        return None


def _ve_bang(du_lieu, rows=None, can_trai=("x", "y = f(x)", "kiểu", "điểm", "đặc điểm"), tieu_de_the=None):
    """
    Vẽ bảng từ dict {tên_cột: [chuỗi]} theo độ rộng cửa sổ hiện tại.
    Cột thấp ưu tiên bị ẩn khi hẹp, ô dài tự xuống dòng (tối đa 3 dòng); quá hẹp thì chuyển dạng thẻ.
    Trả về danh sách cột bị ẩn.
    """
    cot = list(du_lieu)
    if not cot:
        return []
    n = len(du_lieu[cot[0]])
    cot = [c for i, c in enumerate(cot) if i == 0 or any(v != "" for v in du_lieu[c])]     # bỏ cột trống hoàn toàn
    uu = {c: _UU_TIEN.get(c, 90 - 5 * i) for i, c in enumerate(cot)}
    uu[cot[0]] = 100
    minw = {c: _MIN_W.get(c, 6) for c in cot}

    def tinh(W):
        nat = {}
        for c in cot:
            r = max([do_rong_hien_thi(str(c))] + [do_rong_hien_thi(v) for v in du_lieu[c]])
            tran = {"y = f(x)": max(40, W // 2), "đặc điểm": 40, "ý nghĩa": 70, "kiểu": 22}.get(c, 60)
            nat[c] = min(r, max(tran, do_rong_hien_thi(str(c))))
        return tinh_bo_cuc_bang(cot, nat, W, uu, minw), nat
    W = rong_man_hinh()
    MAN_HINH.dang_ky_tinh_san(lambda cw: tinh(cw))
    san = MAN_HINH.ket_qua_san.get(W)
    cuc, nat = san if san is not None else tinh(W)
    if cuc is None or W < 48 and len(cot) > 4:                         # ---- dạng thẻ
        _ve_the(du_lieu, rows, cot, n, W)
        return ["(dạng thẻ)"]
    giu, rong = cuc
    an = [c for c in cot if c not in giu]
    ten = " │ ".join(can_le(str(c), rong[c], trai=(c in can_trai)) for c in giu)
    print(dam(ten))
    print(xam("─┼─".join("─" * rong[c] for c in giu)))
    for i in range(n):
        o = {}
        for c in giu:
            v = du_lieu[c][i]
            if do_rong_hien_thi(v) <= rong[c]:
                o[c] = [v]
            elif c in _BOC_O:
                o[c] = boc_chu(v, rong[c], toi_da=3)
            else:
                o[c] = [cat_theo_rong(v, rong[c])]
        so_dong = max(len(x) for x in o.values())
        for k in range(so_dong):
            dong = " │ ".join(can_le(o[c][k] if k < len(o[c]) else "", rong[c], trai=(c in can_trai)) for c in giu)
            print(_mau_theo_kind(rows[i], dong) if rows is not None else dong)
    if an:
        print(xam("(cửa sổ %d cột: đã ẩn cột %s — nới rộng cửa sổ rồi gõ  ve  để thấy đủ)" % (W, ", ".join(an))))
    return an


def _ve_the(du_lieu, rows, cot, n, W):
    """Dạng thẻ cho màn hình rất hẹp: mỗi dòng dữ liệu là một khối nhỏ."""
    for i in range(n):
        dau = "#%s  x = %s" % (du_lieu[cot[0]][i], du_lieu[cot[1]][i] if len(cot) > 1 else "")
        thanh = [dau]
        for c in cot[2:]:
            v = du_lieu[c][i]
            if v != "":
                thanh.append("  %s: %s" % (c, v))
        txt = "\n".join(thanh)
        for d in txt.split("\n"):
            for dd in boc_chu(d, W - 1):
                print(_mau_theo_kind(rows[i], dd) if rows is not None else dd)
        print(xam("·" * min(W, 20)))


# ===========================================================================
#  4. SỐ HỌC: nguyên tố, chính phương, Fibonacci, phân tích thừa số ...
# ===========================================================================
_NGUYEN_TO_NHO = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
_SO_HOAN_HAO = (6, 28, 496, 8128, 33550336, 8589869056, 137438691328,
                2305843008139952128, 2658455991569831744654692615953842176)
_GIOI_HAN_BIT = 4096     # số nguyên lớn hơn thế này thì bỏ qua các phép thử số học nặng


_GIOI_HAN_BIT_SYMPY = 20000     # số nguyên tố lớn hơn mức này (bit) thì không thử


def la_nguyen_to(n):
    """
    Kiểm tra nguyên tố. Trả về BA trạng thái:
      True  = nguyên tố   |   False = hợp số   |   None = CHƯA XÁC ĐỊNH (quá lớn, hoặc thiếu sympy).
    Miller–Rabin tất định tới 3.3e24; lớn hơn thì dùng sympy.isprime (tới 20000 bit) nếu có.
    """
    if n < 2:
        return False
    for p in _NGUYEN_TO_NHO:
        if n == p:
            return True
        if n % p == 0:
            return False
    if n < 1681:       # 41**2
        return True
    bits = n.bit_length()
    if n >= 3317044064679887385961981:
        if sy is not None and bits <= _GIOI_HAN_BIT_SYMPY:
            try:
                return bool(sy.isprime(n))
            except Exception:
                pass
        if bits > _GIOI_HAN_BIT:
            return None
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
    if r is None:
        raise ValueError("isprime: không xác định được (số quá lớn%s)" % ("" if sy is not None else ", thiếu sympy"))
    return 1 if r else 0


def nextprime(n):
    n = _ep_nguyen(n, "nextprime")
    if n.bit_length() > 64 and sy is not None and n.bit_length() <= _GIOI_HAN_BIT_SYMPY:
        ok, v = chay_co_thoi_gian(lambda: int(sy.nextprime(n)))
        if ok:
            return v
        raise ValueError("nextprime: không tìm được trong thời gian cho phép (%s)" % v)
    n += 1
    while True:
        r = la_nguyen_to(n)
        if r is None:
            raise ValueError("nextprime: số quá lớn, không xác định được tính nguyên tố")
        if r:
            return n
        n += 1


def prevprime(n):
    n = _ep_nguyen(n, "prevprime")
    if n <= 2:
        raise ValueError("không có số nguyên tố nhỏ hơn 2")
    if n.bit_length() > 64 and sy is not None and n.bit_length() <= _GIOI_HAN_BIT_SYMPY:
        ok, v = chay_co_thoi_gian(lambda: int(sy.prevprime(n)))
        if ok:
            return v
        raise ValueError("prevprime: không tìm được trong thời gian cho phép (%s)" % v)
    n -= 1
    while n >= 2:
        r = la_nguyen_to(n)
        if r is None:
            raise ValueError("prevprime: số quá lớn, không xác định được tính nguyên tố")
        if r:
            return n
        n -= 1
    raise ValueError("không có số nguyên tố nhỏ hơn 2")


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


# ---------------------------------------------------------------------------
#  4b. Kiểu số học mở rộng (đối xứng, Harshad, Armstrong, bán nguyên tố, ...)
# ---------------------------------------------------------------------------
def _chu_so_list(n):
    return [int(c) for c in str(abs(n))]


def la_doi_xung(n):
    s = str(n)
    return n >= 0 and s == s[::-1]


def la_harshad(n):
    return n > 0 and n % sum(_chu_so_list(n)) == 0


def la_armstrong(n):
    if n < 0:
        return False
    d = _chu_so_list(n)
    k = len(d)
    return sum(c ** k for c in d) == n


def la_hanh_phuc(n):
    if n < 1:
        return False
    da_thay = set()
    while n != 1 and n not in da_thay:
        da_thay.add(n)
        n = sum(c * c for c in _chu_so_list(n))
    return n == 1


def la_lap_so(n):
    s = str(abs(n))
    return len(s) > 1 and len(set(s)) == 1


def la_pronic(n):
    return n >= 0 and la_chinh_phuong(4 * n + 1)


def la_so_lucas(n):
    if n < 1:
        return False
    a = 5 * n * n
    return la_chinh_phuong(a + 20) or (a - 20 >= 0 and la_chinh_phuong(a - 20))


def la_so_fermat(n):
    m = n - 1
    return n >= 3 and la_luy_thua_2(m) and la_luy_thua_2(m.bit_length() - 1)


def la_dang_mersenne(n):
    return n >= 3 and ((n + 1) & n) == 0


def la_catalan(n):
    if n < 1:
        return False
    c, k = 1, 0
    while c < n:
        c = c * 2 * (2 * k + 1) // (k + 2)
        k += 1
    return c == n


def la_luy_thua_hoan_hao(n):
    """n = m^k với m >= 2, k >= 2."""
    if n < 4:
        return False
    for k in range(2, n.bit_length() + 1):
        r = _inroot(n, k)
        if r < 2:
            break
        if r ** k == n:
            return True
    return False


def phan_loai_so_hoc_nang(n):
    """Nhãn số học cần phân tích thừa số (chỉ n >= 1 và <= 64 bit)."""
    t = set()
    if n < 1 or n.bit_length() > 64:
        return t
    pt = phan_tich_thua_so(n)
    if pt is None:
        return t
    omega = sum(pt.values())
    if n > 1:
        if all(e == 1 for e in pt.values()):
            t.add("khong_chua_binh_phuong")
        if omega == 2:
            t.add("ban_nguyen_to")
        if len(pt) == 1 and omega >= 2:
            t.add("luy_thua_nguyen_to")
    sg = 1
    for p, e in pt.items():
        sg *= (p ** (e + 1) - 1) // (p - 1)
    if sg - n > n:
        t.add("thua")
    elif sg - n < n:
        t.add("thieu")
    if all(e % 2 == 0 for p, e in pt.items() if p % 4 == 3):
        t.add("tong_hai_binh_phuong")
    if n >= 4 and la_luy_thua_hoan_hao(n):
        t.add("luy_thua_hoan_hao")
    if n > 1 and len(pt) == 1 and omega == 1:         # nguyên tố
        if la_nguyen_to(n - 2) or la_nguyen_to(n + 2):
            t.add("nguyen_to_sinh_doi")
        if la_nguyen_to(2 * n + 1):
            t.add("nguyen_to_sophie")
        if n >= 5 and la_nguyen_to((n - 1) // 2):
            t.add("nguyen_to_an_toan")
        if la_dang_mersenne(n):
            t.add("nguyen_to_mersenne")
        if la_so_fermat(n):
            t.add("nguyen_to_fermat")
        if la_doi_xung(n):
            t.add("nguyen_to_doi_xung")
    return t


def bieu_dien_thap_phan(F, toi_da=60):
    """Số hữu tỉ -> chuỗi thập phân, chu kỳ trong ngoặc: 1/7 -> 0.(142857). Trả về (chuỗi, độ_dài_chu_kỳ|0|None)."""
    F = Fraction(F)
    am = F < 0
    F = abs(F)
    ip, r, d = F.numerator // F.denominator, F.numerator % F.denominator, F.denominator
    so, da_thay = [], {}
    while r and r not in da_thay and len(so) < toi_da * 4:
        da_thay[r] = len(so)
        r *= 10
        so.append(str(r // d))
        r %= d
    dau = "-" if am else ""
    if r == 0:
        return dau + (str(ip) + ("." + "".join(so) if so else "")), 0
    if r in da_thay:
        i = da_thay[r]
        return "%s%d.%s(%s)" % (dau, ip, "".join(so[:i]), "".join(so[i:])), len(so) - i
    return "%s%d.%s…" % (dau, ip, "".join(so)), None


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
        if self.giam and not _la_vc(self.start) and not _la_vc(self.end):
            # duyệt GIẢM giữa hai đầu hữu hạn: gốc lưới là start (start, start-h, start-2h, ...) chứ không phải end
            if self.dang_phan_so:
                n = int((self.start - self.end) // h)
                return [self.start - k * h for k in range(n, -1, -1)]          # trả về dạng tăng dần; sinh() sẽ đảo lại
            sf, ef, hf = float(self.start), float(self.end), float(h)
            n = int(math.floor((sf - ef) / hf + 1e-9))
            return [sf - k * hf for k in range(n, -1, -1)]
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

    def __init__(self, backend=None, che_do=None, an_toan=None):
        self.backend = backend or CFG.backend
        self.che_do = che_do or CFG.che_do
        self.an_toan = CFG.an_toan if an_toan is None else an_toan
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
    s = s.replace("&&", " and ").replace(";", " and ")
    s = re.sub(r"\bvà\b", " and ", s)
    s = re.sub(r"\bhoặc\b", " or ", s)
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


_AST_CAM_AN_TOAN = (ast.Attribute, ast.Subscript, ast.Slice, ast.ListComp, ast.GeneratorExp, ast.SetComp,
                    ast.Starred, ast.Dict, ast.Set, ast.keyword)


def _kiem_tra_ast(cay, an_toan=True):
    """
    Kiểm tra cây cú pháp trước khi biên dịch.
    * Luôn chặn: nút lạ, tên/thuộc tính bắt đầu bằng '_'.
    * Chế độ AN TOÀN (mặc định): chỉ cho phép phép toán + gọi hàm toán có sẵn theo TÊN + lambda + điều kiện if.
      Cấm: truy cập thuộc tính (module.hàm), chỉ số [..], comprehension/generator (vòng lặp), từ điển/tập,
      chuỗi ký tự, gọi hàm không phải tên, tham số mặc định/biến số lượng của lambda.
    """
    for n in ast.walk(cay):
        if not isinstance(n, _AST_OK):
            raise LoiBieuThuc("cú pháp không được hỗ trợ: %s" % type(n).__name__)
        if isinstance(n, ast.Name) and n.id.startswith("_"):
            raise LoiBieuThuc("tên không hợp lệ: %s" % n.id)
        if isinstance(n, ast.Attribute) and n.attr.startswith("_"):
            raise LoiBieuThuc("không được truy cập thuộc tính riêng: %s" % n.attr)
        if isinstance(n, ast.Constant) and isinstance(n.value, (bytes,)):
            raise LoiBieuThuc("hằng bytes không hỗ trợ")
        if not an_toan:
            continue
        if isinstance(n, _AST_CAM_AN_TOAN):
            raise LoiBieuThuc("chế độ an toàn không cho phép '%s' (truy cập thuộc tính / chỉ số / vòng lặp / từ điển). "
                              "Nếu biểu thức do chính bạn viết: cauhinh an_toan off" % type(n).__name__)
        if isinstance(n, ast.Constant) and isinstance(n.value, str):
            raise LoiBieuThuc("chế độ an toàn không cho phép chuỗi ký tự trong biểu thức")
        if isinstance(n, ast.Call) and not isinstance(n.func, ast.Name):
            raise LoiBieuThuc("chế độ an toàn chỉ cho gọi hàm theo tên (vd sin(x)), không gọi kiểu  a.b(x)  hay  f(x)(y)")
        if isinstance(n, ast.arguments) and (n.defaults or n.kw_defaults or n.vararg or n.kwarg or n.kwonlyargs or n.posonlyargs):
            raise LoiBieuThuc("lambda trong chế độ an toàn chỉ nhận tham số thường, không mặc định / *args")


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
            if a == 0 and b < 0:
                _raise_zero()
            fa = Fraction(a)
            if abs(b) * max(fa.numerator.bit_length(), fa.denominator.bit_length(), 1) > 3_000_000 and abs(fa) not in (0, 1):
                if mp is not None:                       # tránh dựng số nguyên khổng lồ
                    with mp.workdps(30):
                        return (mp.mpf(fa.numerator) / fa.denominator) ** b
                raise OverflowError("số quá lớn")
            return _chuan_pq(fa ** b)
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
    if ctx.an_toan:
        # tước mọi module / lớp / hàm tổng quát: biểu thức chỉ còn thấy các hàm TOÁN HỌC đã đóng gói
        for ten in ("math", "cmath", "statistics", "itertools", "functools", "operator", "fractions", "decimal",
                    "np", "numpy", "sp", "mp", "mpmath", "sy", "sympy", "Fraction", "Decimal"):
            ns.pop(ten, None)
        bi = {k: v for k, v in bi.items() if k in ("abs", "min", "max", "round", "int", "float", "complex", "bool",
                                                    "divmod", "pow", "tuple")}
    ns["__builtins__"] = bi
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
#  6b. BẤT PHƯƠNG TRÌNH (bpt): so sánh, chuỗi a<f<b, hệ  and / or / not
# ===========================================================================
_TEN_OP = {ast.Lt: "<", ast.LtE: "<=", ast.Gt: ">", ast.GtE: ">=", ast.Eq: "==", ast.NotEq: "!="}
_OP_THOA = {"<": lambda g: g < 0, "<=": lambda g: g <= 0, ">": lambda g: g > 0,
            ">=": lambda g: g >= 0, "==": lambda g: g == 0, "!=": lambda g: g != 0}


def _la_bbt(n):
    """Biểu thức cấp cao nhất là so sánh (hoặc and/or/not của các so sánh)?"""
    if isinstance(n, ast.Compare):
        return all(type(o) in _TEN_OP for o in n.ops)
    if isinstance(n, ast.BoolOp):
        return all(_la_bbt(v) for v in n.values)
    if isinstance(n, ast.UnaryOp) and isinstance(n.op, ast.Not):
        return _la_bbt(n.operand)
    return False


def _tach_bbt(n, toan_hang):
    """Tách cây bbt thành cấu trúc; các toán hạng được gom vào list toan_hang (AST)."""
    if isinstance(n, ast.Compare):
        idx = []
        for e in [n.left] + list(n.comparators):
            toan_hang.append(e)
            idx.append(len(toan_hang) - 1)
        return ("cmp", [_TEN_OP[type(o)] for o in n.ops], idx)
    if isinstance(n, ast.BoolOp):
        return ("and" if isinstance(n.op, ast.And) else "or", [_tach_bbt(v, toan_hang) for v in n.values])
    return ("not", _tach_bbt(n.operand, toan_hang))


def _dau_hieu(a, b):
    """Dấu của (a − b): -1, 0, +1. Số thực dấu phẩy động dùng dung sai; so sánh số phức -> TypeError."""
    def thuc(v):
        if isinstance(v, bool):
            return int(v)
        if isinstance(v, complex):
            if v.imag != 0:
                raise TypeError("không so sánh được số phức (bất đẳng thức chỉ có nghĩa trên ℝ)")
            return v.real
        if _la_mp(v) and isinstance(v, mp.mpc):
            if v.imag != 0:
                raise TypeError("không so sánh được số phức (bất đẳng thức chỉ có nghĩa trên ℝ)")
            return v.real
        return v
    a, b = thuc(a), thuc(b)
    if _la_sy(a) or _la_sy(b):
        d = sy.sympify(a) - sy.sympify(b)
        if d == 0:
            return 0
        if d.is_real is False:
            raise TypeError("không so sánh được số phức (bất đẳng thức chỉ có nghĩa trên ℝ)")
        if d.is_positive is True:
            return 1
        if d.is_negative is True:
            return -1
        v = sy.N(d, CFG.dps + 10)
        if v.is_real is False or v.has(sy.nan):
            raise TypeError("không so sánh được (không phải số thực)")
        return 0 if abs(v) < sy.Float(10) ** (-(CFG.dps * 3 // 5)) else (1 if v > 0 else -1)
    for v in (a, b):
        if isinstance(v, float) and v != v:
            raise ValueError("NaN: không so sánh được")
    if isinstance(a, float) and math.isinf(a) or isinstance(b, float) and math.isinf(b):
        return (a > b) - (a < b)
    d = a - b
    if isinstance(d, (int, Fraction)):
        return (d > 0) - (d < 0)
    if _la_mp(d):
        scale = max(1, abs(a), abs(b))
        if abs(d) <= scale * mp.mpf(10) ** (-(CFG.dps * 3 // 5)):
            return 0
        return 1 if d > 0 else -1
    if d != d:
        raise ValueError("NaN: không so sánh được")
    scale = max(1.0, abs(float(a)), abs(float(b)))
    if abs(d) <= CFG.dung_sai * scale:
        return 0
    return 1 if d > 0 else -1


# ===========================================================================
#  7. ĐỐI TƯỢNG BIỂU THỨC
# ===========================================================================
class BieuThuc:
    """Biên dịch một phương trình (chuỗi hoặc hàm Python) và gọi tại một điểm."""

    def __init__(self, nguon, ten="", backend=None, che_do=None, chi_hang=False, an_toan=None):
        self.nguon = nguon
        self.ten = ten
        self.ctx = NgCanh(backend, che_do, an_toan)
        self.kieu = "ham"            # ham | phuong_trinh | python
        self.bien = "x"
        self.vt = self.vp = None
        self.van_ban_py = ""
        self.chi_hang = chi_hang
        self.bbt_ct = None           # cấu trúc bất phương trình (nếu kieu == "bbt")
        self.hieu_nguon = None       # biểu thức số "VT − VP" dùng cho phân tích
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
        _kiem_tra_ast(cay, self.ctx.an_toan)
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
        than_goc = cay.body
        if _la_bbt(than_goc):
            toan_hang = []
            self.bbt_ct = _tach_bbt(than_goc, toan_hang)
            self.kieu = "bbt"
            ct = self.bbt_ct
            if ct[0] == "cmp" and len(ct[2]) == 2:
                self.hieu_nguon = "(%s) - (%s)" % (ast.unparse(toan_hang[ct[2][0]]), ast.unparse(toan_hang[ct[2][1]]))
            elif ct[0] == "cmp" and len(ct[2]) == 3:
                self.hieu_nguon = ast.unparse(toan_hang[ct[2][1]])
            than_goc = ast.Tuple(elts=toan_hang, ctx=ast.Load())
        bd = _BienDoi(self.ctx)
        thân = bd.visit(than_goc)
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

    def _nguon_so(self):
        """Nguồn dùng cho phân tích số (bbt: VT − VP, hoặc hạng giữa của a < f < b)."""
        if self.kieu == "bbt":
            return self.hieu_nguon if self.hieu_nguon is not None else "x*nan"
        return self.nguon

    def danh_gia_bbt(self, vals):
        """vals = bộ giá trị các toán hạng. Trả về (thỏa, giá_trị_hiển_thị, là_logic)."""
        def ev(nut):
            t = nut[0]
            if t == "cmp":
                _, ops, idx = nut
                ok = True
                for k, op in enumerate(ops):
                    ok = ok and _OP_THOA[op](_dau_hieu(vals[idx[k]], vals[idx[k + 1]]))
                return ok
            if t == "and":
                return all([ev(c) for c in nut[1]])
            if t == "or":
                return any([ev(c) for c in nut[1]])
            return not ev(nut[1])
        ct = self.bbt_ct
        thoa = bool(ev(ct))
        if ct[0] == "cmp" and len(ct[2]) == 2:
            return thoa, vals[0] - vals[1], False
        if ct[0] == "cmp" and len(ct[2]) == 3:
            return thoa, vals[1], False
        return thoa, (1 if thoa else 0), True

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
        if self.kieu == "bbt":
            if self.hieu_nguon is not None and len(self.bbt_ct[2]) == 2:
                hien = "y = VT − VP = %s" % self.hieu_nguon
            elif self.hieu_nguon is not None:
                hien = "y = hạng giữa = %s" % self.hieu_nguon
            else:
                hien = "hệ nhiều điều kiện: y = 1 (đúng) / 0 (sai)"
            return "BPT:  %s      [%s]" % (str(self.nguon).strip(), hien)
        return "f(%s) = %s" % (self.bien, str(self.nguon).strip())

    # ---------------------------------------------------------------
    def ham_float(self, che_do="thuc", nhanh=0):
        """Hàm f(float) -> float (NaN nếu lỗi / phức) dùng cho tối ưu, tìm nghiệm."""
        bt = BieuThuc(self._nguon_so(), backend="py", che_do=che_do)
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
        bt = BieuThuc(self._nguon_so(), backend="py", che_do="phuc")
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
            bt = BieuThuc(self._nguon_so(), backend="mp", che_do=che_do)
        except LoiBieuThuc:
            return None
        return bt.f

    def bieu_thuc_sympy(self):
        """(biểu_thức_sympy, ký_hiệu) hoặc None nếu không chuyển được (tùy khúc, hàm Python...)."""
        if self._cache_sym != "chua":
            return self._cache_sym
        kq = None
        if sy is not None and self.kieu != "python" and (self.kieu != "bbt" or self.hieu_nguon is not None):
            try:
                bt = BieuThuc(self._nguon_so(), backend="sym", che_do="tu_dong")
                X = sy.Symbol(bt.bien)
                e = bt.f(X)
                if not isinstance(e, (list, tuple, set)) and isinstance(sy.sympify(e), sy.Expr):
                    kq = (sy.sympify(e), X)
            except Exception:
                kq = None
        self._cache_sym = kq
        return kq


_LUONG_TREO = []          # các luồng nền đã quá giờ nhưng chưa kết thúc
_GIOI_HAN_LUONG_TREO = 3


def chay_co_thoi_gian(fn, giay=None):
    """
    Chạy fn() có giới hạn thời gian -> (True, kết_quả) hoặc (False, lý_do).
    * Chạy trong luồng nền; quá giờ thì bỏ đi (luồng sympy treo không thể tắt).
    * Nếu đã có quá nhiều luồng treo thì KHÔNG tạo thêm (tránh 'can't start new thread').
    * Nếu hệ thống không cho tạo luồng (Termux / giới hạn tài nguyên) thì chạy trực tiếp.
    """
    giay = giay or CFG.thoi_gian_sympy
    _LUONG_TREO[:] = [t for t in _LUONG_TREO if t.is_alive()]
    if len(_LUONG_TREO) >= _GIOI_HAN_LUONG_TREO:
        return False, "sympy đang bận vì các phép tính trước bị quá giờ (khởi động lại chương trình để giải phóng)"
    kq = {}

    def lam():
        try:
            kq["v"] = fn()
            kq["ok"] = True
        except BaseException as ex:  # noqa
            kq["loi"] = ex
    try:
        t = threading.Thread(target=lam, daemon=True)
        t.start()
    except RuntimeError:                       # can't start new thread -> chạy thẳng, không có giới hạn giờ
        try:
            return True, fn()
        except Exception as ex:  # noqa
            return False, str(ex)[:100]
    t.join(giay)
    if t.is_alive():
        _LUONG_TREO.append(t)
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
                 "_tags", "_tags2", "_bd", "sym_txt", "x_vc", "thoa")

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
        self._tags2 = None
        self._bd = None
        self.sym_txt = None
        self.x_vc = False
        self.thoa = None             # True/False với bất phương trình / phương trình; None nếu không áp dụng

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
        if self.ghi_chu == "logic":
            return "logic (đúng/sai)"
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


def _gan_thoa(bt, kq):
    """Phương trình VT = VP: thỏa khi F = 0. Bất phương trình ±∞: theo dấu của giới hạn."""
    if kq.x_vc and bt.kieu == "phuong_trinh":
        return
    if bt.kieu == "phuong_trinh":
        if kq.kind in ("int", "frac", "real"):
            kq.thoa = (kq.Fre == 0)
        elif kq.kind == "complex":
            kq.thoa = False
    elif bt.kieu == "bbt" and not kq.x_vc:
        pass            # dòng ±∞ của bbt được xử lý ở _hoan_thien_bbt_vo_cuc


def _thoa_theo_dau(bt, kq):
    """Dự phòng khi không có điểm tiệm cận: đúng/sai theo dấu của giới hạn VT − VP."""
    if not (bt.bbt_ct and bt.bbt_ct[0] == "cmp" and len(bt.bbt_ct[2]) == 2):
        return None
    if kq.kind == "pinf":
        sg = 1
    elif kq.kind == "ninf":
        sg = -1
    elif kq.kind in ("int", "frac", "real") and kq.Fre != 0:
        sg = (kq.Fre > 0) - (kq.Fre < 0)
    else:
        return None
    return all(_OP_THOA[op](sg) for op in bt.bbt_ct[1])


def _diem_bbt(bt, x, raw, loai, rows):
    """Một điểm của bất phương trình: tính đúng/sai + giá trị hiển thị."""
    try:
        thoa, gt, logic = bt.danh_gia_bbt(raw)
    except KeyboardInterrupt:
        raise
    except Exception as ex:  # noqa
        rows.append(KetQua.tu_loi(x, ex, loai))
        return
    kq = KetQua.tu_gia_tri(x, gt, bt.ctx, loai, 0)
    kq.thoa = thoa
    if logic:
        kq.ghi_chu = "logic"
        kq._bd = "đúng" if thoa else "sai"
    rows.append(kq)


def _hoan_thien_bbt_vo_cuc(ds):
    """Hàng ±∞ của bất phương trình: xét các điểm rất xa (±10^k) cùng phía; nhất quán thì lấy, dao động thì báo."""
    rows = ds.rows
    for r in rows:
        if not r.x_vc or ds.bt.kieu != "bbt":
            continue
        dau = 1 if r.x > 0 else -1
        ung = [q for q in rows if q.loai_diem == "tiệm cận" and isinstance(q.x, (int, Fraction, float))
               and (q.x > 0) == (dau > 0) and q.kind != "err"]
        gt = {q.thoa for q in ung if q.thoa is not None}
        if len(gt) == 1:
            r.thoa = gt.pop()
            r.ghi_chu = (r.ghi_chu + "; " if r.ghi_chu else "") + "thỏa/không theo các điểm rất xa (ổn định)"
        elif len(gt) > 1:
            r.thoa = None
            r.ghi_chu = (r.ghi_chu + "; " if r.ghi_chu else "") + "lúc đúng lúc sai ở xa: không có xu hướng (hàm dao động)"
        else:
            r.thoa = _thoa_theo_dau(ds.bt, r)


def _xuat_ket_qua(bt, x, raw, loai, rows):
    """Thêm 1 hoặc nhiều KetQua (đa trị) vào rows."""
    if isinstance(raw, (list, tuple, set, frozenset)):
        vals = list(raw)
        if not vals:
            rows.append(KetQua.tu_loi(x, ValueError("hàm trả về danh sách rỗng"), loai))
            return
        for j, v in enumerate(vals):
            kq = KetQua.tu_gia_tri(x, v, bt.ctx, loai, j)
            _gan_thoa(bt, kq)
            rows.append(kq)
    else:
        kq = KetQua.tu_gia_tri(x, raw, bt.ctx, loai, 0)
        _gan_thoa(bt, kq)
        rows.append(kq)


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
            han_chot = t0 + CFG.thoi_gian_chay_toi_da if CFG.thoi_gian_chay_toi_da > 0 else None
            for i, d in enumerate(diem):
                if han_chot is not None and (i & 255) == 0 and time.time() > han_chot:
                    ds.bi_ngat = True
                    sys.stderr.write("\n! quá thời gian cho phép %.0fs (cauhinh thoi_gian_chay_toi_da) — dừng ở điểm %d/%d\n" % (
                        CFG.thoi_gian_chay_toi_da, i, n))
                    break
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
                if bt.kieu == "bbt":
                    _diem_bbt(bt, x, raw, d.loai, rows)
                else:
                    _xuat_ket_qua(bt, x, raw, d.loai, rows)
    except KeyboardInterrupt:
        ds.bi_ngat = True
    if hien_tien_do:
        sys.stderr.write("\r" + " " * 60 + "\r")
    ds.thoi_gian = time.time() - t0
    _hoan_thien_bbt_vo_cuc(ds)
    ds.danh_so()
    return ds


def _tinh_vo_cuc(bt, x, loai, rows, cache):
    dau = 1 if x > 0 else -1
    if bt.kieu == "bbt" and bt.hieu_nguon is None:
        kq = KetQua(x, loai)
        kq.kind, kq.loi, kq.loi_loai, kq.x_vc = "err", "hệ nhiều điều kiện: không xét giới hạn tại ∞", "limit", True
        rows.append(kq)
        return
    try:
        v, nguon, ghi = gioi_han_vo_cuc(bt, dau)
        kq_list = []
        _xuat_ket_qua(bt, x, v, loai, kq_list)
        for kq in kq_list:
            kq.ghi_chu = ghi
            kq.x_vc = True
            if bt.kieu == "phuong_trinh":
                kq.thoa = None
        rows.extend(kq_list)
        return
    except LoiGioiHan as ex:
        loi_gh = str(ex)
    except Exception as ex:  # noqa
        loi_gh = str(ex)
    # dự phòng: đánh giá trực tiếp tại ±inf
    try:
        if bt.kieu == "bbt":
            raise ValueError("bbt")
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

BANG_NHAN.update([
    # --- logic (bất phương trình / phương trình) ---
    ("thoa",          ("THỎA bất phương trình / phương trình tại x", ["sat", "true", "dung", "nghiem_dung"])),
    ("khong_thoa",    ("KHÔNG thỏa (điều kiện sai)", ["unsat", "false", "sai"])),
    # --- số học nâng cao (số nguyên) ---
    ("doi_xung",      ("số đối xứng (palindrome) thập phân: 121, 1331", ["palindrome"])),
    ("harshad",       ("chia hết cho tổng các chữ số (Harshad/Niven)", ["niven"])),
    ("armstrong",     ("số Armstrong: 153 = 1³+5³+3³", ["narcissistic"])),
    ("hanh_phuc",     ("số hạnh phúc (happy number): 7, 19, 100", ["happy"])),
    ("lap_so",        ("các chữ số giống nhau: 11, 777", ["repdigit"])),
    ("pronic",        ("tích hai số liên tiếp n(n+1): 2, 6, 12, 20", ["oblong"])),
    ("lucas_so",      ("số Lucas: 2, 1, 3, 4, 7, 11, 18", ["lucas"])),
    ("fermat_so",     ("số Fermat 2^(2^k)+1: 3, 5, 17, 257", ["fermat"])),
    ("dang_mersenne", ("dạng 2^k − 1: 3, 7, 15, 31", ["mersenne_form"])),
    ("catalan_so",    ("số Catalan: 1, 2, 5, 14, 42", ["catalan"])),
    ("luy_thua_hoan_hao", ("lũy thừa đúng m^k (k ≥ 2): 8, 27, 36", ["perfect_power"])),
    ("khong_chua_binh_phuong", ("không chia hết cho bình phương nào > 1 (squarefree)", ["squarefree"])),
    ("ban_nguyen_to", ("tích đúng 2 số nguyên tố (semiprime): 6, 15, 49", ["semiprime"])),
    ("luy_thua_nguyen_to", ("p^k với p nguyên tố, k ≥ 2: 4, 8, 9, 25", ["prime_power"])),
    ("thua",          ("số dư (abundant): tổng ước thực sự > n: 12, 18, 20", ["abundant"])),
    ("thieu",         ("số thiếu (deficient): tổng ước thực sự < n", ["deficient"])),
    ("tong_hai_binh_phuong", ("viết được a² + b² (a, b nguyên): 5, 13, 25", ["sum_two_squares"])),
    ("nguyen_to_sinh_doi", ("nguyên tố sinh đôi: p±2 cũng nguyên tố", ["twin_prime"])),
    ("nguyen_to_sophie", ("nguyên tố Sophie Germain: 2p+1 cũng nguyên tố", ["sophie_germain"])),
    ("nguyen_to_an_toan", ("nguyên tố an toàn: (p−1)/2 cũng nguyên tố", ["safe_prime"])),
    ("nguyen_to_mersenne", ("nguyên tố Mersenne 2^k − 1", ["mersenne_prime"])),
    ("nguyen_to_fermat", ("nguyên tố Fermat: 3, 5, 17, 257, 65537", ["fermat_prime"])),
    ("nguyen_to_doi_xung", ("nguyên tố đối xứng: 11, 101, 131", ["palindromic_prime"])),
    # --- hữu tỉ ---
    ("phan_so_don_vi", ("phân số đơn vị ±1/n", ["unit_fraction"])),
    ("thap_phan_huu_han", ("hữu tỉ có thập phân HỮU HẠN (mẫu chỉ có thừa số 2, 5)", ["terminating"])),
    ("thap_phan_tuan_hoan", ("hữu tỉ có thập phân vô hạn TUẦN HOÀN (vd 1/3, 1/7)", ["repeating"])),
    ("luong_nhi_phan", ("mẫu là lũy thừa của 2 (số nhị phân hữu hạn)", ["dyadic"])),
    ("phan_so_that_su", ("phân số thực sự: |y| < 1", ["proper"])),
    ("phan_so_khong_that_su", ("phân số không thực sự: |y| > 1", ["improper"])),
    ("nho_hon_1",     ("|y| < 1 (số thực)", ["lt1", "abs_lt1"])),
    ("lon_hon_1",     ("|y| > 1 (số thực)", ["gt1", "abs_gt1"])),
    # --- thực / vô tỉ ---
    ("vo_ti_bac2",    ("vô tỉ bậc 2: nghiệm của ax²+bx+c=0 (hệ số ≤ 60), vd √2, (1+√5)/2", ["quadratic_irrational", "surd"])),
    ("boi_huu_ti_pi", ("y = (p/q)·π với q ≤ 12", ["pi_multiple"])),
    ("dai_so",        ("số đại số (sympy chứng minh được)", ["algebraic"])),
    ("sieu_viet",     ("số siêu việt (sympy chứng minh được): π, e, ...", ["transcendental"])),
    # --- phức ---
    ("goc1",          ("phức ở góc phần tư I   (Re>0, Im>0)", ["quadrant1", "q1"])),
    ("goc2",          ("phức ở góc phần tư II  (Re<0, Im>0)", ["quadrant2", "q2"])),
    ("goc3",          ("phức ở góc phần tư III (Re<0, Im<0)", ["quadrant3", "q3"])),
    ("goc4",          ("phức ở góc phần tư IV  (Re>0, Im<0)", ["quadrant4", "q4"])),
    ("re_nguyen",     ("phần thực là số nguyên", ["re_int"])),
    ("im_nguyen",     ("phần ảo là số nguyên", ["im_int"])),
    ("re_huu_ti",     ("phần thực là số hữu tỉ", ["re_rational"])),
    ("im_huu_ti",     ("phần ảo là số hữu tỉ", ["im_rational"])),
    ("modul_nguyen",  ("|z| là số nguyên (vd 3+4i có |z|=5)", ["int_modulus"])),
    ("can_don_vi",    ("căn của 1 (|z|=1, arg/2π hữu tỉ mẫu ≤ 24): ±1, ±i, ...", ["root_of_unity"])),
    ("eisenstein",    ("số nguyên Eisenstein a + bω (ω = e^{2πi/3})", ["eisenstein_int"])),
    ("gauss_nguyen_to", ("số nguyên tố Gauss: 1+i, 3, 2+i, ...", ["gaussian_prime"])),
])

# nhãn "nặng" (cần phân tích thừa số / tìm đa thức): chỉ tính khi được hỏi tới
NHAN_NANG = {
    "khong_chua_binh_phuong", "ban_nguyen_to", "luy_thua_nguyen_to", "thua", "thieu", "tong_hai_binh_phuong",
    "nguyen_to_sinh_doi", "nguyen_to_sophie", "nguyen_to_an_toan", "nguyen_to_mersenne", "nguyen_to_fermat",
    "nguyen_to_doi_xung", "luy_thua_hoan_hao", "vo_ti_bac2", "boi_huu_ti_pi", "dai_so", "sieu_viet",
    "modul_nguyen", "can_don_vi", "eisenstein", "gauss_nguyen_to",
}

# phân nhóm để in bảng nhãn cho dễ đọc
NHOM_NHAN = collections.OrderedDict([
    ("1. TỒN TẠI / LỖI", ["ton_tai", "ton_tai_vc", "khong_ton_tai", "huu_han", "loi", "nan", "vc", "vc_duong", "vc_am", "vc_phuc"]),
    ("2. THỎA / KHÔNG THỎA (bất phương trình, phương trình)", ["thoa", "khong_thoa"]),
    ("3. TẬP SỐ (ℕ ⊂ ℤ ⊂ ℚ ⊂ ℝ ⊂ ℂ)", ["nguyen", "tu_nhien", "nguyen_duong", "nguyen_am", "huu_ti", "phan_so", "vo_ti", "vo_ti_chac", "thuc", "phuc", "moi_phuc"]),
    ("4. DẤU / CỠ", ["zero", "duong", "am", "khong_am", "khong_duong", "doan_01", "nho_hon_1", "lon_hon_1", "gan_nguyen", "gan_0", "rat_lon", "rat_nho"]),
    ("5. SỐ NGUYÊN: tính chất cơ bản", ["chan", "le", "nguyen_to", "hop_so", "chinh_phuong", "lap_phuong", "hoan_hao", "fib", "tam_giac", "luy_thua_2", "giai_thua_so"]),
    ("6. SỐ NGUYÊN: nâng cao", ["doi_xung", "harshad", "armstrong", "hanh_phuc", "lap_so", "pronic", "lucas_so", "fermat_so", "dang_mersenne", "catalan_so",
                               "luy_thua_hoan_hao", "khong_chua_binh_phuong", "ban_nguyen_to", "luy_thua_nguyen_to", "thua", "thieu", "tong_hai_binh_phuong"]),
    ("7. SỐ NGUYÊN TỐ: các loại", ["nguyen_to_sinh_doi", "nguyen_to_sophie", "nguyen_to_an_toan", "nguyen_to_mersenne", "nguyen_to_fermat", "nguyen_to_doi_xung"]),
    ("8. HỮU TỈ", ["phan_so_don_vi", "thap_phan_huu_han", "thap_phan_tuan_hoan", "luong_nhi_phan", "phan_so_that_su", "phan_so_khong_that_su"]),
    ("9. VÔ TỈ / ĐẠI SỐ", ["vo_ti_bac2", "boi_huu_ti_pi", "dai_so", "sieu_viet"]),
    ("10. SỐ PHỨC", ["ao", "gauss", "phuc_huu_ti", "don_vi", "goc1", "goc2", "goc3", "goc4", "re_nguyen", "im_nguyen", "re_huu_ti", "im_huu_ti",
                    "modul_nguyen", "can_don_vi", "eisenstein", "gauss_nguyen_to"]),
    ("11. ĐỘ CHÍNH XÁC", ["xap_xi", "chinh_xac", "da_tri"]),
    ("12. KIỂU PYTHON GỐC", ["py_int", "py_float", "py_complex", "py_fraction", "py_mpf", "py_sympy", "py_decimal"]),
    ("13. LOẠI ĐIỂM TRÊN LƯỚI", ["diem_luoi", "diem_vc", "diem_tiem_can"]),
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
    if kq.thoa is True:
        t.add("thoa")
    elif kq.thoa is False:
        t.add("khong_thoa")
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
        if Fre > 0 and Fim > 0:
            t.add("goc1")
        elif Fre < 0 and Fim > 0:
            t.add("goc2")
        elif Fre < 0 and Fim < 0:
            t.add("goc3")
        elif Fre > 0 and Fim < 0:
            t.add("goc4")
        if Fre.denominator == 1:
            t.add("re_nguyen")
        if Fim.denominator == 1:
            t.add("im_nguyen")
        if kq._huu_ti_dn(Fre):
            t.add("re_huu_ti")
        if kq._huu_ti_dn(Fim):
            t.add("im_huu_ti")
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
    if abs(Fre) < 1:
        t.add("nho_hon_1")
    elif abs(Fre) > 1:
        t.add("lon_hon_1")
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
        if n.bit_length() <= 200:
            if la_doi_xung(n):
                t.add("doi_xung")
            if la_lap_so(n):
                t.add("lap_so")
            if n > 0:
                if la_harshad(n):
                    t.add("harshad")
                if la_armstrong(n):
                    t.add("armstrong")
                if la_hanh_phuc(n):
                    t.add("hanh_phuc")
                if la_so_lucas(n):
                    t.add("lucas_so")
                if la_so_fermat(n):
                    t.add("fermat_so")
                if la_dang_mersenne(n):
                    t.add("dang_mersenne")
                if la_catalan(n):
                    t.add("catalan_so")
            if la_pronic(n):
                t.add("pronic")
        return
    if k == "frac":
        t.update(("huu_ti", "phan_so"))
        d = Fre.denominator
        if abs(Fre.numerator) == 1:
            t.add("phan_so_don_vi")
        if d & (d - 1) == 0:
            t.add("luong_nhi_phan")
        d2 = d
        while d2 % 2 == 0:
            d2 //= 2
        while d2 % 5 == 0:
            d2 //= 5
        t.add("thap_phan_huu_han" if d2 == 1 else "thap_phan_tuan_hoan")
        t.add("phan_so_that_su" if abs(Fre) < 1 else "phan_so_khong_that_su")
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


def _la_gauss_nguyen_to(a, b):
    a, b = abs(a), abs(b)
    if a == 0 or b == 0:
        c = max(a, b)
        return c % 4 == 3 and bool(la_nguyen_to(c))
    return bool(la_nguyen_to(a * a + b * b))


def tao_nhan_nang(kq):
    """Nhãn nặng (phân tích thừa số, nhận dạng đại số...) — tính lười khi cần, có cache."""
    if kq._tags2 is not None:
        return kq._tags2
    t = set()
    k = kq.kind
    try:
        if k == "int":
            n = int(kq.Fre)
            if n.bit_length() <= _GIOI_HAN_BIT:
                t |= phan_loai_so_hoc_nang(n)
            if n in (1, -1):
                t.add("can_don_vi")
        elif k in ("frac", "real"):
            v = kq.re
            if v == v and not math.isinf(v) and v != 0:
                r = v / math.pi
                fr = Fraction(r).limit_denominator(12)
                if abs(r - float(fr)) <= 1e-10 * max(1.0, abs(r)):
                    t.add("boi_huu_ti_pi")
                if k == "real" and mp is not None and not kq.chinh_xac:
                    with mp.workdps(15):
                        pl = mp.findpoly(v, 2, maxcoeff=60, tol=1e-10)
                    if pl:
                        t.add("vo_ti_bac2")
            if kq.chinh_xac and kq.raw is not None and _la_sy(kq.raw):
                if kq.raw.is_algebraic is True:
                    t.add("dai_so")
                if kq.raw.is_transcendental is True:
                    t.add("sieu_viet")
                if k == "real" and len(str(kq.raw)) < 60 and kq.raw.is_algebraic is True and sy is not None:
                    try:
                        if sy.degree(sy.minimal_polynomial(kq.raw, sy.Symbol("_x"))) == 2:
                            t.add("vo_ti_bac2")
                    except Exception:
                        pass
        elif k == "complex":
            Fre, Fim = kq.Fre, kq.Fim
            m2 = Fre * Fre + Fim * Fim
            if m2.denominator == 1 and la_chinh_phuong(m2.numerator):
                t.add("modul_nguyen")
            mod = kq.modul()
            if abs(mod - 1.0) <= 1e-9:
                ang = kq.goc() / (2 * math.pi)
                fr = Fraction(ang).limit_denominator(24)
                if abs(ang - float(fr)) <= 1e-9:
                    t.add("can_don_vi")
            b = 2 * kq.im / math.sqrt(3)
            if abs(b - round(b)) <= 1e-9 * max(1, abs(b)):
                a_ = kq.re + round(b) / 2
                if abs(a_ - round(a_)) <= 1e-9 * max(1, abs(a_)):
                    t.add("eisenstein")
            if Fre.denominator == 1 and Fim.denominator == 1 and _la_gauss_nguyen_to(int(Fre), int(Fim)):
                t.add("gauss_nguyen_to")
    except Exception:
        pass
    kq._tags2 = frozenset(t)
    return kq._tags2


def tat_ca_nhan(kq):
    """Nhãn nhẹ + nặng."""
    return tao_nhan(kq) | tao_nhan_nang(kq)


_NGAN = [
    ("nguyen_to", "ng.tố"), ("nguyen_to_sinh_doi", "sinh đôi"), ("nguyen_to_mersenne", "Mersenne"),
    ("nguyen_to_sophie", "Sophie"), ("nguyen_to_an_toan", "an toàn"), ("nguyen_to_fermat", "Fermat"),
    ("ban_nguyen_to", "bán ng.tố"), ("luy_thua_nguyen_to", "p^k"), ("hop_so", "hợp số"),
    ("hoan_hao", "hoàn hảo"), ("thua", "dư"), ("thieu", "thiếu"),
    ("chinh_phuong", "c.phương"), ("lap_phuong", "l.phương"), ("luy_thua_hoan_hao", "m^k"),
    ("fib", "Fib"), ("lucas_so", "Lucas"), ("catalan_so", "Catalan"), ("tam_giac", "t.giác"),
    ("pronic", "n(n+1)"), ("luy_thua_2", "2^k"), ("dang_mersenne", "2^k-1"), ("giai_thua_so", "k!"),
    ("armstrong", "Armstrong"), ("harshad", "Harshad"), ("hanh_phuc", "hạnh phúc"),
    ("doi_xung", "đối xứng"), ("lap_so", "lặp số"), ("khong_chua_binh_phuong", "sqfree"),
    ("tong_hai_binh_phuong", "a²+b²"),
    ("chan", "chẵn"), ("le", "lẻ"),
    ("phan_so_don_vi", "1/n"), ("thap_phan_huu_han", "TP hữu hạn"), ("thap_phan_tuan_hoan", "TP tuần hoàn"),
    ("luong_nhi_phan", "nhị phân"),
    ("vo_ti_bac2", "vô tỉ bậc 2"), ("boi_huu_ti_pi", "bội π"), ("dai_so", "đại số"), ("sieu_viet", "siêu việt"),
    ("gauss_nguyen_to", "Gauss-tố"), ("gauss", "Gauss"), ("eisenstein", "Eisenstein"),
    ("can_don_vi", "căn của 1"), ("modul_nguyen", "|z| nguyên"), ("ao", "ảo"), ("don_vi", "|z|=1"),
    ("goc1", "góc I"), ("goc2", "góc II"), ("goc3", "góc III"), ("goc4", "góc IV"),
    ("gan_nguyen", "≈nguyên"), ("gan_0", "≈0"), ("rat_lon", "rất lớn"), ("rat_nho", "rất nhỏ"),
]


def dac_diem_ngan(kq, toi_da=4):
    """Chuỗi ngắn các đặc điểm nổi bật (cho cột 'đặc điểm' trong bảng)."""
    t = tat_ca_nhan(kq)
    out = [ten for k, ten in _NGAN if k in t]
    if "da_tri" in t:
        out.append("nhánh%d" % kq.nhanh)
    if len(out) > toi_da:
        out = out[:toi_da] + ["+%d" % (len(out) - toi_da)]
    return ", ".join(out)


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
        if ten in BI_DANH or ten.lower() in BI_DANH:
            ch = BI_DANH.get(ten) or BI_DANH[ten.lower()]
            if ch in NHAN_NANG:
                return ch in tao_nhan_nang(kq)
            return ch in self.tags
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
        phang = ""
        if r1 is not r2:
            a_, b_ = float(r1.x), float(r2.x)
            mau_ = [f(a_ + (b_ - a_) * t) for t in (0.1, 0.3, 0.5, 0.7, 0.9)]
            if all(_huu_han(v) and abs(v - yb) <= 1e-9 * (1 + abs(yb)) for v in mau_):
                phang = "  [hằng trên [%s; %s] — đã kiểm tra 5 điểm giữa]" % (r1.x_txt(), r2.x_txt())
            else:
                phang = "  [các điểm lưới liên tiếp x=%s…%s cùng giá trị; KHÔNG phải đoạn hằng]" % (r1.x_txt(), r2.x_txt())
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
    tieu = {"phuong_trinh": "F(x) = 0  (F = VT − VP)", "bbt": "VT − VP = 0  (các điểm BIÊN của bất phương trình)"}.get(bt.kieu, "f(x) = 0")
    print(dam("▌ Nghiệm của %s" % tieu))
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
        if _la_sy(x0):
            x0m = mp.mpmathify(sy.N(x0, 40))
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


def _ung_vien_tiem_can_dung(ds):
    """Các hoành độ có thể là tiệm cận đứng / lỗ thủng — KHÔNG phụ thuộc vào việc lưới có trúng điểm kỳ dị."""
    bt, rows, mien = ds.bt, ds.rows, ds.mien
    f = bt.ham_float("thuc" if bt.ctx.che_do == "thuc" else "tu_dong")
    lo, hi = _lo_hi_thuc(mien)
    W = float(mien.cua_so)
    a_eff = lo if _huu_han(lo) else ((hi - W) if _huu_han(hi) else -W)
    b_eff = hi if _huu_han(hi) else ((lo + W) if _huu_han(lo) else W)
    ung = []
    for r in rows:                                   # (1) điểm lưới bị lỗi
        if r.kind in ("err", "nan") and not r.x_vc and r.loai_diem == "lưới" and r.nhanh == 0:
            try:
                ung.append(float(r.x))
            except Exception:
                pass
    try:                                             # (2) quét thích nghi: đổi dấu + độ lớn tăng vọt, biên miền
        qs = _quet_cau_truc(f, a_eff, b_eff)
        ung += qs["cuc_diem"] + qs["bien"]
    except Exception:
        pass
    if sy is not None and bt.kieu != "python":       # (3) điểm kỳ dị theo biểu thức ký hiệu
        bs = bt.bieu_thuc_sympy()
        if bs is not None:
            e, X = bs
            Xr = sy.Symbol(X.name, real=True)

            def sing():
                S = sy.singularities(e.subs(X, Xr), Xr)
                if not isinstance(S, sy.FiniteSet):
                    S = S.intersect(sy.Interval(a_eff, b_eff))
                return S
            ok, S = chay_co_thoi_gian(sing)
            if ok and isinstance(S, sy.FiniteSet):
                for p_ in S:
                    try:
                        if p_.is_real:
                            ung.append(float(sy.N(p_)))
                    except Exception:
                        pass
    ung = [x for x in ung if _huu_han(x) and a_eff - 1e-9 <= x <= b_eff + 1e-9]
    return _gop_diem(ung, 1e-6)


def lenh_tiemcan(ds):
    bt, rows = ds.bt, ds.rows
    print(dam("▌ Tiệm cận"))
    # --- đứng ---  (ứng viên: điểm ERR trên lưới + quét thích nghi toàn miền + điểm kỳ dị của sympy)
    dung = []
    for xv in _ung_vien_tiem_can_dung(ds)[:60]:
        x0 = _x_chinh_xac(xv)
        nhan = _nhan_x(xv)[1]
        try:
            p = gioi_han_mot_phia(bt, x0, 1)
            t = gioi_han_mot_phia(bt, x0, -1)
        except Exception:  # noqa
            continue
        kp = KetQua.tu_gia_tri(None, p, NgCanh("sym" if _la_sy(p) else "py", "tu_dong"))
        kt = KetQua.tu_gia_tri(None, t, NgCanh("sym" if _la_sy(t) else "py", "tu_dong"))
        if kp.kind in ("pinf", "ninf") or kt.kind in ("pinf", "ninf"):
            dung.append((nhan, kt.bd(), kp.bd()))
        elif kp.kind in ("int", "frac", "real") and kt.kind == kp.kind and kp.Fre == kt.Fre:
            print("  điểm x = %s: hàm không xác định nhưng có giới hạn hữu hạn %s  -> 'lỗ thủng' (khử được)" % (nhan, kp.bd()))
    if dung:
        for nhan, tr, ph in dung:
            print("  tiệm cận đứng:  x = %s    (trái → %s, phải → %s)" % (nhan, tr, ph))
    else:
        print(xam("  không phát hiện tiệm cận đứng trong miền khảo sát."))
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


# ---------------------------------------------------------------------------
#  tập nghiệm bất phương trình
# ---------------------------------------------------------------------------
def _fmt_diem_sympy(e):
    if e == sy.oo:
        return "+∞"
    if e == -sy.oo:
        return "-∞"
    t = str(e)
    if e.is_Rational:
        return t
    try:
        return "%s (≈%s)" % (t, dinh_dang_float(float(sy.N(e)), 8))
    except Exception:
        return t


def dinh_dang_tap(S):
    """Tập sympy -> ký hiệu khoảng kiểu Việt Nam:  (-∞; 1) ∪ (3; +∞)."""
    if S == sy.S.EmptySet:
        return "∅  (vô nghiệm)"
    if S == sy.S.Reals:
        return "ℝ  (mọi x thực)"
    if isinstance(S, sy.Interval):
        l = "(" if (S.left_open or S.start == -sy.oo) else "["
        r = ")" if (S.right_open or S.end == sy.oo) else "]"
        return "%s%s; %s%s" % (l, _fmt_diem_sympy(S.start), _fmt_diem_sympy(S.end), r)
    if isinstance(S, sy.Union):
        try:
            args = sorted(S.args, key=lambda a: float(sy.N(a.inf)))
        except Exception:
            args = list(S.args)
        return " ∪ ".join(dinh_dang_tap(a) for a in args)
    if isinstance(S, sy.FiniteSet):
        try:
            ph = sorted(S, key=lambda e: float(sy.N(e)))
        except Exception:
            ph = list(S)
        return "{" + "; ".join(_fmt_diem_sympy(e) for e in ph) + "}"
    return str(S)


def _tap_nghiem_sympy(bt):
    """Tập nghiệm CHÍNH XÁC trên ℝ của bất phương trình / hệ (sympy)."""
    bts = BieuThuc(bt.nguon, backend="sym", che_do="tu_dong")
    X = sy.Symbol(bts.bien, real=True)
    vals = bts.f(X)
    R = sy.S.Reals

    def dung(nut):
        t = nut[0]
        if t == "cmp":
            _, ops, idx = nut
            S = R
            for k, op in enumerate(ops):
                a, b = sy.sympify(vals[idx[k]]), sy.sympify(vals[idx[k + 1]])
                if op in ("==", "!="):
                    sol = sy.solveset(sy.Eq(a, b), X, R)
                    if op == "!=":
                        sol = R - sol
                else:
                    rel = {"<": sy.Lt, "<=": sy.Le, ">": sy.Gt, ">=": sy.Ge}[op](a, b)
                    sol = sy.solve_univariate_inequality(rel, X, relational=False)
                S = S.intersect(sol)
            return S
        if t == "and":
            S = R
            for c in nut[1]:
                S = S.intersect(dung(c))
            return S
        if t == "or":
            S = sy.S.EmptySet
            for c in nut[1]:
                S = S.union(dung(c))
            return S
        return R - dung(nut[1])
    return dung(bt.bbt_ct)


def _thoa_float(bt):
    """Hàm x -> True/False/None (None: lỗi/không xác định) bằng py + che_do hiện tại."""
    b2 = BieuThuc(bt.nguon, backend="py", che_do=("tu_dong" if CFG.che_do == "phuc" else CFG.che_do))

    def g(x):
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                return b2.danh_gia_bbt(b2.f(x))[0]
        except Exception:
            return None
    return g


def _dau_nut_dep(b):
    """Làm 'đẹp' một biên số thực: (giá trị Fraction hoặc None, chuỗi hiển thị)."""
    if abs(b - round(b)) < 1e-9 * max(1.0, abs(b)):
        v = Fraction(int(round(b)))
        return v, str(int(round(b)))
    fr = Fraction(b).limit_denominator(1000)
    if abs(float(fr) - b) < 1e-10 * max(1.0, abs(b)):
        return fr, "%d/%d" % (fr.numerator, fr.denominator)
    nd = nhan_dang_gia_tri(b)
    return None, (nd if nd else "≈" + dinh_dang_float(b, 10))


def _tinh_bien(g, x_dung, x_sai):
    """Chia đôi giữa điểm thỏa và không thỏa -> vị trí biên."""
    a, b = float(x_dung), float(x_sai)
    for _ in range(90):
        m = 0.5 * (a + b)
        if g(m):            # None (lỗi/không xác định) coi như không thỏa
            a = m
        else:
            b = m
    return 0.5 * (a + b)


def _khoang_theo_luoi(ds, g):
    luoi = sorted([r for r in ds.rows if r.loai_diem == "lưới" and not r.x_vc and r.nhanh == 0],
                  key=lambda r: float(r.x))
    runs, cur, prev = [], None, None
    for r in luoi:
        if r.thoa is True:
            if cur is None:
                cur = {"a": r, "truoc": prev}
            cur["b"] = r
        else:
            if cur is not None:
                cur["sau"] = r
                runs.append(cur)
                cur = None
        prev = r
    if cur is not None:
        cur["sau"] = None
        runs.append(cur)
    vc_trai = next((r for r in ds.rows if r.x_vc and isinstance(r.x, float) and r.x < 0 and r.thoa), None)
    vc_phai = next((r for r in ds.rows if r.x_vc and isinstance(r.x, float) and r.x > 0 and r.thoa), None)
    kq = []
    for run in runs:
        a, b = run["a"], run["b"]
        # --- biên trái ---
        if run["truoc"] is None:
            if vc_trai is not None:
                bt_, kin_t = "-∞", False
            else:
                v, txt = _dau_nut_dep(float(a.x))
                bt_, kin_t = txt, True
        elif run["truoc"].thoa is not True:
            bd = _tinh_bien(g, a.x, run["truoc"].x)
            v, txt = _dau_nut_dep(bd)
            kin_t = bool(g(v)) if v is not None else False
            bt_ = txt
        else:
            bt_, kin_t = dinh_dang_x(run["truoc"].x), False
        # --- biên phải ---
        if run["sau"] is None:
            if vc_phai is not None:
                bp_, kin_p = "+∞", False
            else:
                v, txt = _dau_nut_dep(float(b.x))
                bp_, kin_p = txt, True
        elif run["sau"].thoa is not True:
            bd = _tinh_bien(g, b.x, run["sau"].x)
            v, txt = _dau_nut_dep(bd)
            kin_p = bool(g(v)) if v is not None else False
            bp_ = txt
        else:
            bp_, kin_p = dinh_dang_x(run["sau"].x), False
        if bt_ == bp_ and kin_t and kin_p:
            kq.append("{%s}" % bt_)
        else:
            kq.append("%s%s; %s%s" % ("[" if kin_t else "(", bt_, bp_, "]" if kin_p else ")"))
    return kq


def lenh_bpt(ds):
    bt, rows = ds.bt, ds.rows
    if bt.kieu not in ("bbt", "phuong_trinh"):
        in_canh_bao("phương trình hiện tại không phải bất phương trình. Thử:  pt x^2 - 4x + 3 > 0   (hoặc  pt 1 < x^2 <= 9 )")
        return
    thoa = [r for r in rows if r.thoa is True and not r.x_vc]
    sai = [r for r in rows if r.thoa is False and not r.x_vc]
    loi = [r for r in rows if r.thoa is None and r.kind in ("err", "nan") and not r.x_vc]
    print(dam("▌ %s" % ("Tập nghiệm của bất phương trình" if bt.kieu == "bbt" else "Nghiệm của phương trình")))
    print("  %s %d điểm lưới THỎA    %s %d KHÔNG thỏa    %s %d điểm ERR (không xác định)" % (
        xanh_la("✓"), len(thoa), do_("✗"), len(sai), vang("–"), len(loi)))
    if bt.kieu == "phuong_trinh":
        ds_x = ", ".join(r.x_txt() for r in thoa[:12])
        print("  nghiệm đúng trên lưới: %s%s" % (ds_x or "(không có)", " …" if len(thoa) > 12 else ""))
        print(xam("  xem toàn bộ nghiệm (kể cả phức): lệnh  nghiem"))
        return
    # ---- 1. chính xác (sympy)
    if sy is not None:
        ok, S = chay_co_thoi_gian(lambda: _tap_nghiem_sympy(bt))
        if ok:
            print("  " + dam("Tập nghiệm CHÍNH XÁC:") + "   x ∈ " + xanh_la(dinh_dang_tap(S)))
        else:
            print(xam("  (sympy không giải được dạng đóng: %s — dùng kết quả theo lưới bên dưới)" % S))
    else:
        print(xam("  (chưa cài sympy: chỉ có kết quả theo lưới)"))
    # ---- 2. theo lưới + tinh chỉnh biên
    try:
        khoang = _khoang_theo_luoi(ds, _thoa_float(bt))
    except Exception as ex:  # noqa
        khoang = []
        print(xam("  (không tinh chỉnh được biên: %s)" % ex))
    if khoang:
        print("  " + dam("Theo lưới (biên đã tinh chỉnh):") + "  x ∈ " + " ∪ ".join(khoang))
    elif not thoa:
        print("  không có điểm lưới nào thỏa (lưới quá thưa hoặc vô nghiệm).")
    vc = [r for r in rows if r.x_vc and r.thoa is not None]
    for r in rows:
        if r.x_vc:
            if r.thoa is None:
                print("  x→%s: %s" % (r.x_txt(), vang("không có xu hướng rõ ràng (dao động hoặc không xác định)")))
            else:
                print("  x→%s: %s" % (r.x_txt(), (xanh_la("thỏa") if r.thoa else do_("không thỏa")) + xam(" (xét các điểm rất xa ±10^k)")))
    print(xam("  Gợi ý:  loc thoa  (chỉ xem điểm thỏa)   loc sai  (điểm không thỏa)   nghiem  (các điểm biên)"))


# ===========================================================================
#  13c. BẢNG BIẾN THIÊN  (lệnh  bbt)
# ===========================================================================
def _lo_hi_thuc(mien):
    lo, hi = (mien.end, mien.start) if mien.giam else (mien.start, mien.end)
    return float(lo), float(hi)


def _huu_han(v):
    return v == v and not math.isinf(v)


def _gan_nhau(a, b, tol=1e-7):
    if math.isinf(a) or math.isinf(b):
        return a == b
    return abs(a - b) <= tol * (1 + max(abs(a), abs(b)))


def _diem_mau_khoang(a, b):
    """Các điểm mẫu nằm trong khoảng (a, b) (a, b có thể là ±∞)."""
    if _huu_han(a) and _huu_han(b):
        return [a + (b - a) * t for t in (0.04, 0.17, 0.33, 0.5, 0.67, 0.83, 0.96)]
    if not _huu_han(a) and _huu_han(b):
        return [b - 10.0 ** k for k in (3, 2, 1, 0, -1)]
    if _huu_han(a) and not _huu_han(b):
        return [a + 10.0 ** k for k in (-1, 0, 1, 2, 3)]
    return [-1000.0, -100.0, -10.0, -1.0, 0.0, 1.0, 10.0, 100.0, 1000.0]


def _huong_khoang(f, a, b):
    """+1 đồng biến, -1 nghịch biến, 0 hằng, None không đơn điệu / không xác định (trên khoảng a<x<b)."""
    xs = _diem_mau_khoang(a, b)
    vs = [f(x) for x in xs]
    vs = [v for v in vs if _huu_han(v)]
    if len(vs) < 3:
        return None
    d = [vs[i + 1] - vs[i] for i in range(len(vs) - 1)]
    tol = 1e-10 * max(1.0, max(abs(v) for v in vs))
    if all(abs(t) <= tol for t in d):
        return 0
    if all(t >= -tol for t in d):
        return 1
    if all(t <= tol for t in d):
        return -1
    return None


def _quet_cau_truc(f, a_eff, b_eff, N=900):
    """
    Quét hàm trên [a_eff, b_eff]: tìm biên miền xác định, cực điểm và cực trị số học.
    Trả về dict: bien (list x), cuc_diem (list x), cuc_tri (list (x, 'max'|'min')).
    """
    xs = [a_eff + (b_eff - a_eff) * i / N for i in range(N + 1)]
    vs = [f(x) for x in xs]
    ok = [_huu_han(v) for v in vs]
    bien, cuc_diem, cuc_tri = [], [], []
    # --- biên miền xác định (valid <-> invalid) ---
    for i in range(N):
        if ok[i] != ok[i + 1]:
            lo, hi = xs[i], xs[i + 1]
            lo_ok = ok[i]
            for _ in range(70):
                m = 0.5 * (lo + hi)
                if _huu_han(f(m)) == lo_ok:
                    lo = m
                else:
                    hi = m
            bien.append(0.5 * (lo + hi))
    # --- cực điểm: đổi dấu kèm độ lớn tăng vọt, hoặc đỉnh |f| khổng lồ ---
    for i in range(N):
        if ok[i] and ok[i + 1] and (vs[i] < 0) != (vs[i + 1] < 0) and vs[i] != 0 and vs[i + 1] != 0:
            lo, hi, slo = xs[i], xs[i + 1], vs[i] < 0
            for _ in range(80):
                m = 0.5 * (lo + hi)
                fm = f(m)
                if not _huu_han(fm):
                    break
                if (fm < 0) == slo:
                    lo = m
                else:
                    hi = m
            c = 0.5 * (lo + hi)
            dl = 1e-7 * (1 + abs(c))
            big = max(abs(f(c - dl)), abs(f(c + dl)))
            if big > 1e5 and big > 1e3 * (1 + max(abs(vs[i]), abs(vs[i + 1]))) * 0 + 1e5:
                cuc_diem.append(c)
    for i in range(1, N):
        if ok[i - 1] and ok[i] and ok[i + 1] and abs(vs[i]) > 1e4 and abs(vs[i]) >= abs(vs[i - 1]) and abs(vs[i]) >= abs(vs[i + 1]) \
                and (vs[i] < 0) == (vs[i - 1] < 0) == (vs[i + 1] < 0):
            try:
                xm, _ = _tinh_toi_uu(lambda t: -abs(f(t)) if _huu_han(f(t)) else 0.0, xs[i - 1], xs[i + 1], "min")
            except Exception:
                xm = xs[i]
            dl = 1e-7 * (1 + abs(xm))
            if max(abs(f(xm - dl)), abs(f(xm + dl))) > 1e6:
                cuc_diem.append(xm)
    # --- cực trị số học (trong từng đoạn liên tục) ---
    i = 0
    while i <= N:
        if not ok[i]:
            i += 1
            continue
        j = i
        while j + 1 <= N and ok[j + 1]:
            j += 1
        seg = list(range(i, j + 1))
        nhom = []
        for k in seg:
            if nhom and vs[nhom[-1][-1]] == vs[k]:
                nhom[-1].append(k)
            else:
                nhom.append([k])
        for g in range(1, len(nhom) - 1):
            v, va, vb = vs[nhom[g][0]], vs[nhom[g - 1][0]], vs[nhom[g + 1][0]]
            if (v > va and v > vb) or (v < va and v < vb):
                loai = "max" if v > va else "min"
                a, b = xs[nhom[g - 1][-1]], xs[nhom[g + 1][0]]
                if any(_gan_nhau(c, xs[nhom[g][0]], 1e-4) for c in cuc_diem):
                    continue                              # đỉnh do cực điểm, không phải cực trị
                try:
                    xm, _ = _tinh_toi_uu(f, a, b, loai)
                except Exception:
                    xm = xs[nhom[g][0]]
                cuc_tri.append((xm, loai))
        i = j + 1
    return dict(bien=bien, cuc_diem=cuc_diem, cuc_tri=cuc_tri)


def _gop_diem(ds_x, tol=1e-6):
    kq = []
    for x in sorted(ds_x):
        if not kq or not _gan_nhau(kq[-1], x, tol):
            kq.append(x)
    return kq


def _bieu_dien_pi(x, tol=1e-6):
    """x ≈ (p/q)·π với q ≤ 12 -> (Fraction p/q, chuỗi) hoặc None."""
    if x == 0 or not _huu_han(x):
        return None
    r = x / math.pi
    fr = Fraction(r).limit_denominator(12)
    if fr == 0 or abs(r - float(fr)) > tol * (1 + abs(r)):
        return None
    p, q = fr.numerator, fr.denominator
    dau = "-" if p < 0 else ""
    p = abs(p)
    tu = "π" if p == 1 else "%dπ" % p
    return fr, "%s%s%s" % (dau, tu, "" if q == 1 else "/%d" % q)


def _nhan_x(x):
    """Nhãn đẹp cho một hoành độ số (Fraction nếu nhận ra)."""
    if x == INF:
        return None, "+∞"
    if x == -INF:
        return None, "-∞"
    fr, txt = _dau_nut_dep(x)
    if fr is None and txt.startswith("≈"):
        pi_ = _bieu_dien_pi(x)
        if pi_ is not None:
            return None, pi_[1]
    return fr, txt


def _x_chinh_xac(x):
    """Hoành độ -> Fraction nếu 'đẹp', sympy (p/q)·π nếu là bội của π, ngược lại float."""
    if isinstance(x, (int, Fraction)):
        return x
    fr, _ = _dau_nut_dep(x)
    if fr is not None and abs(float(fr) - x) < 1e-9 * (1 + abs(x)):
        return fr
    if sy is not None:
        pi_ = _bieu_dien_pi(x, 1e-9)
        if pi_ is not None:
            return sy.Rational(pi_[0].numerator, pi_[0].denominator) * sy.pi
    return x


def _gioi_han_chu(bt, x, dau):
    """Giới hạn một phía tại x (hoặc ±∞) -> (số float để so sánh, chuỗi hiển thị) hoặc (None, '?')."""
    try:
        if _la_vc(x):
            v = gioi_han_vo_cuc(bt, 1 if x > 0 else -1)[0]
        else:
            v = gioi_han_mot_phia(bt, _x_chinh_xac(x), dau)
        kq = KetQua.tu_gia_tri(None, v, NgCanh("sym" if _la_sy(v) else "py", "tu_dong"))
        if kq.kind in ("pinf", "ninf", "int", "frac", "real"):
            txt = kq.bd().replace("≈", "") if kq.kind in ("int", "frac") else kq.bd()
            if kq.kind == "frac":
                txt = "%d/%d" % (kq.Fre.numerator, kq.Fre.denominator)
            return kq.re, txt
        return None, kq.bd()
    except Exception:
        return None, "?"


def _gia_tri_chu(bt, f, x, exact=None):
    """Giá trị f(x) tại điểm hữu hạn: (số, chuỗi)."""
    v = f(x)
    if not _huu_han(v):
        return None, "?"
    txt = None
    if exact is not None and sy is not None:
        try:
            bs = bt.bieu_thuc_sympy()
            if bs is not None:
                e, X = bs
                g = sy.simplify(e.subs(X, exact))
                if g.is_real:
                    txt = str(g).replace("**", "^")
                    if not g.is_Rational:
                        txt += " ≈%s" % dinh_dang_float(float(sy.N(g)), 6)
        except Exception:
            txt = None
    if txt is None:
        nd = nhan_dang_gia_tri(v)
        txt = nd if nd else dinh_dang_float(v, 7)
    return v, txt


def _can_giua(s, w):
    d = do_rong_hien_thi(s)
    if d >= w:
        return s
    t = w - d
    return " " * (t // 2) + s + " " * (t - t // 2)


def lenh_bang_bien_thien(ds):
    """Lập bảng biến thiên của hàm số thực trên miền [start, end]."""
    bt, mien = ds.bt, ds.mien
    f = bt.ham_float("thuc")
    lo, hi = _lo_hi_thuc(mien)
    W = float(mien.cua_so)
    a_eff = lo if _huu_han(lo) else ((hi - W) if _huu_han(hi) else -W)
    b_eff = hi if _huu_han(hi) else ((lo + W) if _huu_han(lo) else W)
    if bt.kieu == "bbt" and bt.hieu_nguon is None:
        in_canh_bao("đây là HỆ nhiều điều kiện, không có một hàm số duy nhất để lập bảng biến thiên.")
        return
    print(dam("▌ BẢNG BIẾN THIÊN") + xam("   hàm: %s   trên miền: %s" % (("y = " + bt._nguon_so().replace("**", "^")) if bt.kieu == "bbt" and bt.hieu_nguon else str(bt.nguon).strip(),
                                                                       "[%s; %s]" % (dinh_dang_x(lo), dinh_dang_x(hi)))))
    # ---------- 1. cấu trúc số học ----------
    cau_truc = _quet_cau_truc(f, a_eff, b_eff)
    # ---------- 2. điểm dừng chính xác (sympy) ----------
    diem_chinh_xac = {}              # x(float) -> biểu thức sympy chính xác
    day_du = False
    bs = bt.bieu_thuc_sympy()
    dao_ham_txt = None
    if bs is not None and sy is not None:
        e, X = bs
        Xr = sy.Symbol(X.name, real=True)

        def giai():
            d1 = sy.diff(e.subs(X, Xr), Xr).subs(Xr, X)
            kc = sy.Interval(-sy.oo if not _huu_han(lo) else sy.nsimplify(lo), sy.oo if not _huu_han(hi) else sy.nsimplify(hi))
            sol = sy.solveset(d1.subs(X, Xr), Xr, kc)
            return d1, sol
        ok, v = chay_co_thoi_gian(giai)
        if ok:
            d1, sol = v
            try:
                dao_ham_txt = str(sy.simplify(d1)).replace("**", "^")
            except Exception:
                dao_ham_txt = str(d1).replace("**", "^")
            if isinstance(sol, sy.FiniteSet):
                day_du = True
                for p in sol:
                    try:
                        if p.is_real:
                            diem_chinh_xac[float(sy.N(p))] = p
                    except Exception:
                        pass
    if dao_ham_txt:
        print("  f'(x) = %s" % dao_ham_txt)
    # ---------- 3. gom các hoành độ đặc biệt ----------
    err_luoi = []
    for r in ds.rows:
        if r.kind == "err" and not r.x_vc and r.loai_diem == "lưới" and r.nhanh == 0:
            try:
                xe = float(r.x)
            except Exception:
                continue
            dl = 1e-6 * (1 + abs(xe))
            if (not _huu_han(lo) or xe > lo + 1e-9) and (not _huu_han(hi) or xe < hi - 1e-9) \
                    and _huu_han(f(xe - dl)) and _huu_han(f(xe + dl)):
                err_luoi.append(xe)
    cuc_diem = _gop_diem(cau_truc["cuc_diem"] + cau_truc["bien"] + err_luoi, 1e-6)
    ds_dung = list(diem_chinh_xac.keys())
    so_cuc_tri = [x for x, _ in cau_truc["cuc_tri"]]
    so_cuc_tri = [x for x in so_cuc_tri if not any(_gan_nhau(x, k, 1e-5) for k in ds_dung)]
    cac_x = [x for x in ds_dung + so_cuc_tri if (not _huu_han(lo) or x > lo + 1e-9) and (not _huu_han(hi) or x < hi - 1e-9)]
    if not day_du and not (_huu_han(lo) and _huu_han(hi)):
        cac_x = [x for x in cac_x if a_eff - 1e-9 <= x <= b_eff + 1e-9]
        print(xam("  (không giải được f'(x)=0 trọn vẹn: bảng chỉ xét các điểm trong khoảng [%s; %s])" % (dinh_dang_float(a_eff, 6), dinh_dang_float(b_eff, 6))))
    # loại điểm trùng với cực điểm / biên miền
    cac_x = [x for x in cac_x if not any(_gan_nhau(x, c, 1e-6) for c in cuc_diem)]
    dac_biet = {}                    # x -> loại
    for c in cuc_diem:
        if (not _huu_han(lo) or c > lo + 1e-9) and (not _huu_han(hi) or c < hi - 1e-9):
            dac_biet[c] = "cuc"
    for x in _gop_diem(cac_x, 1e-6):
        dac_biet[x] = "dung"
    def lam_dep(x):
        if not _huu_han(x) or x in diem_chinh_xac:
            return x
        fr, _ = _dau_nut_dep(x)
        if fr is not None and abs(float(fr) - x) < 1e-6 * (1 + abs(x)):
            return float(fr)
        pi_ = _bieu_dien_pi(x)
        if pi_ is not None:
            return float(pi_[0]) * math.pi
        return x
    dac_biet = {lam_dep(k): v for k, v in dac_biet.items()}
    nut_x = _gop_diem([lo, hi] + list(dac_biet.keys()), 1e-9)
    # ---------- 4. phân loại khoảng và nút ----------
    def mid_ok(a, b):
        pts = _diem_mau_khoang(a, b)
        return sum(1 for x in pts if _huu_han(f(x))) >= max(2, len(pts) // 2)
    khoang = []
    for i in range(len(nut_x) - 1):
        a, b = nut_x[i], nut_x[i + 1]
        xd = mid_ok(a, b)
        khoang.append(dict(a=a, b=b, xd=xd, h=_huong_khoang(f, a, b) if xd else None))
    nut = []
    for i, x in enumerate(nut_x):
        trai = khoang[i - 1] if i > 0 else None
        phai = khoang[i] if i < len(khoang) else None
        nut.append(dict(x=x, trai=trai, phai=phai))
    # ---------- 5. tính giá trị tại các nút ----------
    for n in nut:
        x = n["x"]
        fr, lab = _nhan_x(x)
        n["lab"] = lab
        n["exact"] = None
        for k, p in diem_chinh_xac.items():
            if _huu_han(x) and _gan_nhau(k, x, 1e-6):
                n["exact"] = p
                n["lab"] = str(p).replace("**", "^") + ("" if p.is_Rational else "")
        if not _huu_han(x):
            n["V"] = None
            n["kieu"] = "vc"
            continue
        td, dp = n["trai"] is not None and n["trai"]["xd"], n["phai"] is not None and n["phai"]["xd"]
        v = f(x)
        n["V"] = v if _huu_han(v) else None
        if td and dp:
            if n["V"] is not None:
                dl = 1e-6 * (1 + abs(x))
                if _gan_nhau(f(x - dl), v, 1e-4) and _gan_nhau(f(x + dl), v, 1e-4):
                    n["kieu"] = "lt"
                else:
                    n["kieu"] = "nhay"
            else:
                n["kieu"] = "cuc"
        elif td or dp:
            n["kieu"] = "bien"
        else:
            n["kieu"] = "co_lap"
    # ---------- 6. giá trị (và giới hạn) ở từng nút ----------
    for n in nut:
        x, kind = n["x"], n["kieu"]
        n["L"] = n["R"] = n["val"] = None
        if kind == "vc":
            ke = n["phai"] if n["phai"] is not None else n["trai"]
            if ke is not None and ke["xd"]:
                n["val"] = _gioi_han_chu(bt, x, 1 if x > 0 else -1)
            continue
        if kind == "lt":
            n["val"] = _gia_tri_chu(bt, f, x, n["exact"])
        elif kind in ("cuc", "nhay"):
            n["L"] = _gioi_han_chu(bt, x, -1)
            n["R"] = _gioi_han_chu(bt, x, +1)
            if kind == "cuc" and n["L"][0] is not None and n["R"][0] is not None and _huu_han(n["L"][0]) and \
                    _gan_nhau(n["L"][0], n["R"][0], 1e-6):
                n["kieu"] = "lo"               # lỗ thủng: hai phía cùng giới hạn hữu hạn
                n["val"] = n["L"]
        elif kind == "bien":
            if n["V"] is not None:
                n["val"] = _gia_tri_chu(bt, f, x, n["exact"])
            else:
                n["val"] = _gioi_han_chu(bt, x, +1 if (n["phai"] is not None and n["phai"]["xd"]) else -1)
                n["mo"] = True
    # ---------- 7. dựng các cột ----------
    # mỗi cột: [x, f', f_trên, f_giữa, f_dưới]
    def cot_rong(w_txt=""):
        return ["", "", "", "", ""]
    cols = []
    mui = {1: "↗", -1: "↘", 0: "→", None: "~"}
    dau_fp = {1: "+", -1: "-", 0: "0", None: "?"}

    def so_sanh_muc(v, a, b):
        """Vị trí hàng (0 trên, 1 giữa, 2 dưới) của giá trị v so với 2 láng giềng a, b (None = bỏ qua)."""
        if v is None:
            return 1
        k = [t for t in (a, b) if t is not None]
        if k and all(v > t for t in k) and len(k) >= 1 and (len(k) == 2 or True):
            return 0 if len(k) == 2 or v > k[0] else 1
        if k and all(v < t for t in k):
            return 2
        return 1
    # giá trị số của nút (để chọn hàng cao/thấp)
    def so_nut(n, ben):
        if n["kieu"] in ("cuc", "nhay"):
            return (n["L"] if ben == "L" else n["R"])[0] if (n["L"] and n["R"]) else None
        if n["val"] is not None:
            return n["val"][0]
        return None
    for i, n in enumerate(nut):
        truoc = nut[i - 1] if i > 0 else None
        sau = nut[i + 1] if i + 1 < len(nut) else None
        v_truoc = so_nut(truoc, "R") if truoc else None
        v_sau = so_nut(sau, "L") if sau else None
        if n["kieu"] in ("cuc", "nhay"):
            L, R = n["L"], n["R"]
            c1 = ["", "", "", "", ""]
            cb = [n["lab"], "‖", "‖", "‖", "‖"]
            c2 = ["", "", "", "", ""]
            hl = so_sanh_muc(L[0], v_truoc, None) if L else 1
            hr = so_sanh_muc(R[0], None, v_sau) if R else 1
            if L:
                c1[2 + hl] = L[1]
            if R:
                c2[2 + hr] = R[1]
            cols += [c1, cb, c2]
        else:
            c = [n["lab"], "", "", "", ""]
            if n["val"] is not None:
                val = n["val"]
                txt = val[1] if val else "?"
                if n["kieu"] == "vc" and txt == "?":
                    txt = "∄"
                if n.get("mo") and val:
                    txt = "(%s)" % txt
                if n["kieu"] == "lo" and val:
                    txt = "○%s" % val[1]
                    c[1] = "‖"
                h = so_sanh_muc(val[0] if val else None, v_truoc, v_sau)
                c[2 + h] = txt
            if n["kieu"] == "lt":
                if n["exact"] is not None:
                    c[1] = "0"
                else:
                    d = 1e-6 * (1 + abs(n["x"]))
                    sl = (f(n["x"]) - f(n["x"] - d)) / d
                    sr = (f(n["x"] + d) - f(n["x"])) / d
                    c[1] = "0" if max(abs(sl), abs(sr)) < 1e-3 else "‖"
            cols.append(c)
        if i < len(khoang):
            k = khoang[i]
            if not k["xd"]:
                cols.append(["////", "////", "////", "////", "////"])
            else:
                kc = ["", dau_fp[k["h"]], "", "", ""]
                kc[3] = mui[k["h"]]
                # mũi tên đặt cao hay thấp
                kc[3] = ""
                if k["h"] == 1:
                    kc[4], kc[2] = "", ""
                    kc[3] = "↗"
                elif k["h"] == -1:
                    kc[3] = "↘"
                else:
                    kc[3] = mui[k["h"]]
                cols.append(kc)
    # ---------- 8. in ----------
    nhan_hang = ["x", "f'(x)", "f(x)", "", ""]
    rong = [max(1, max(do_rong_hien_thi(c[r]) for r in range(5))) for c in cols]
    W = rong_man_hinh()
    kha = max(10, W - 9)                         # chỗ cho các cột sau cột nhãn
    khoi, cur, dcur = [], [], 0
    for k in range(len(cols)):
        w = rong[k] + 1
        if cur and dcur + w > kha:
            khoi.append(cur)
            cur, dcur = [], 0
        cur.append(k)
        dcur += w
    if cur:
        khoi.append(cur)
    for bi, kb in enumerate(khoi):
        dong = [can_le(nhan_hang[r], 6) + " │ " + " ".join(_can_giua(cols[k][r], rong[k]) for k in kb) for r in range(5)]
        tong = do_rong_hien_thi(dong[0])
        print(dam(dong[0]))
        print(xam("─" * 7 + "┼" + "─" * (tong - 7)))
        print(dong[1])
        print(xam("─" * 7 + "┼" + "─" * (tong - 7)))
        for r in (2, 3, 4):
            if any(cols[k][r] for k in kb):
                print(dong[r])
        if bi < len(khoi) - 1:
            print(xam("   ⋯ bảng rộng hơn cửa sổ (%d cột): phần tiếp theo ở ngay dưới ⋯" % W))
            print("")
    # ---------- 9. tóm tắt ----------
    dong_bien = []
    for i, k in enumerate(khoang):
        if k["xd"] and k["h"] in (1, -1):
            dong_bien.append((k["a"], k["b"], k["h"]))
    # gộp các khoảng liền kề cùng chiều (qua điểm dừng không đổi chiều)
    gop = []
    for a, b, h in dong_bien:
        if gop and gop[-1][2] == h and _gan_nhau(gop[-1][1], a, 1e-9) and not any(
                _gan_nhau(c, a, 1e-6) and dac_biet.get(c) == "cuc" for c in dac_biet):
            gop[-1] = (gop[-1][0], b, h)
        else:
            gop.append((a, b, h))

    def nhan_nut(x):
        for n in nut:
            if n["x"] == x:
                return n["lab"]
        return _nhan_x(x)[1]

    def kh(a, b):
        return "(%s; %s)" % (nhan_nut(a), nhan_nut(b))
    tang = [kh(a, b) for a, b, h in gop if h == 1]
    giam = [kh(a, b) for a, b, h in gop if h == -1]
    print("")
    print("  " + xanh_la("Đồng biến trên:") + "  " + (" ∪ ".join(tang) if tang else "(không có)"))
    print("  " + do_("Nghịch biến trên:") + " " + (" ∪ ".join(giam) if giam else "(không có)"))
    for i, n in enumerate(nut):
        if n["kieu"] != "lt" or not (n["trai"] and n["phai"]):
            continue
        ht, hp = n["trai"]["h"], n["phai"]["h"]
        if ht == 1 and hp == -1:
            print("  ▲ Cực đại:  x = %s,  y = %s" % (n["lab"], n["val"][1] if n["val"] else "?"))
        elif ht == -1 and hp == 1:
            print("  ▼ Cực tiểu: x = %s,  y = %s" % (n["lab"], n["val"][1] if n["val"] else "?"))
    for n in nut:
        if n["kieu"] == "cuc":
            L, R = n["L"], n["R"]
            print("  ‖ Tiệm cận đứng x = %s  (trái → %s, phải → %s)" % (n["lab"], L[1] if L else "?", R[1] if R else "?"))
        elif n["kieu"] == "lo":
            print("  ○ Lỗ thủng tại x = %s  (hàm không xác định nhưng có giới hạn %s)" % (n["lab"], n["val"][1]))
        elif n["kieu"] == "nhay":
            print("  ‖ Hàm gián đoạn (nhảy) tại x = %s  (trái → %s, phải → %s)" % (n["lab"], n["L"][1] if n["L"] else "?", n["R"][1] if n["R"] else "?"))
    for k in khoang:
        if not k["xd"]:
            print("  //// Hàm không xác định (trong số thực) trên %s" % kh(k["a"], k["b"]))
    for k in khoang:
        if k["xd"] and k["h"] is None:
            print(xam("  ~ trên %s hàm không đơn điệu (dao động) — bảng chỉ mang tính gần đúng" % kh(k["a"], k["b"])))
    print(xam("  Ký hiệu: ↗ đồng biến (f'>0)  ↘ nghịch biến (f'<0)  ‖ không xác định / cực điểm  //// ngoài miền xác định  ○ lỗ thủng"))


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


def _co_pandas():
    return CFG.dung_pandas and pd is not None


def tao_du_lieu(rows, rut_gon=True):
    """Danh sách KetQua -> dict {tên cột: [chuỗi]} (dữ liệu thô cho bảng / DataFrame)."""
    co_thoa = any(r.thoa is not None for r in rows)
    d = collections.OrderedDict()
    d["#"] = [str(r.stt) for r in rows]
    d["x"] = [r.x_txt() for r in rows]
    y = [r.bd() for r in rows]
    d["y = f(x)"] = y if not rut_gon else y          # việc cắt/bọc do bộ bố cục bảng quyết định
    d["kiểu"] = [r.ten_kieu() for r in rows]
    d["∃"] = [r.ton_tai for r in rows]
    if co_thoa:
        d["thỏa"] = [("✓" if r.thoa is True else "✗" if r.thoa is False else "–") for r in rows]
    d["điểm"] = [(("" if r.loai_diem == "lưới" else r.loai_diem) + (" nhánh%d" % r.nhanh if r.nhanh else "")).strip() for r in rows]
    if CFG.cot_dac_diem:
        d["đặc điểm"] = [dac_diem_ngan(r) + (" [lim]" if r.x_vc and r.ghi_chu else "") for r in rows]
    return d


def tao_dataframe(rows, rut_gon=True):
    """Chuyển danh sách KetQua thành pandas.DataFrame."""
    return pd.DataFrame(tao_du_lieu(rows, rut_gon))


def _in_dataframe(df, rows=None, can_trai=("x", "y = f(x)", "kiểu", "điểm", "đặc điểm")):
    """In DataFrame bằng bộ bố cục thích ứng (tự co giãn theo cửa sổ)."""
    return _ve_bang({c: [str(v) for v in df[c].tolist()] for c in df.columns}, rows, can_trai)


def in_bang(rows, tong=None, tieu_de=None):
    """In bảng kết quả theo độ rộng cửa sổ (dữ liệu qua pandas nếu có)."""
    if not rows:
        print(xam("(danh sách trống)"))
        return
    if _co_pandas():
        try:
            df = tao_dataframe(rows)
            _in_dataframe(df, rows)
            return
        except Exception:  # noqa
            pass
    _ve_bang(tao_du_lieu(rows), rows)


def thong_ke(rows):
    """Phân bố kiểu số + nhãn."""
    if not rows:
        print(xam("(trống)"))
        return
    dem = collections.Counter(r.ten_kieu().lstrip("≈") for r in rows)
    n = len(rows)
    print(dam("Phân bố KIỂU SỐ (%d dòng):" % n))
    if _co_pandas():
        dk = pd.Series(dem, name="số dòng").sort_values(ascending=False)
        bang = pd.DataFrame({"kiểu": dk.index, "số dòng": dk.values,
                             "tỉ lệ": ["%.1f%%" % (100.0 * v / n) for v in dk.values],
                             "biểu đồ": ["█" * max(1, int(max(6, min(30, rong_man_hinh() - 44)) * v / n)) for v in dk.values]})
        _in_dataframe(bang, None, can_trai=("kiểu", "biểu đồ"))
    else:
        for k, c in dem.most_common():
            thanh = "█" * max(1, int(30 * c / n))
            print("  %-14s %7d  %5.1f%%  %s" % (k, c, 100.0 * c / n, xam(thanh)))
    ex = collections.Counter(r.ton_tai for r in rows)
    print(dam("Tồn tại:"), "  ".join("%s=%d" % (k, ex.get(k, 0)) for k in ("∃", "∃∞", "∄")))
    if any(r.thoa is not None for r in rows):
        th = collections.Counter(r.thoa for r in rows)
        print(dam("Thỏa  :"), "✓=%d  ✗=%d  –(không xác định)=%d" % (th.get(True, 0), th.get(False, 0), th.get(None, 0)))
    cnt = collections.Counter()
    day_du = n <= 20000
    for r in rows:
        cnt.update(tat_ca_nhan(r) if day_du else tao_nhan(r))
    if not day_du:
        print(xam("  (hơn 20000 dòng: bỏ qua các nhãn nặng như bán nguyên tố, sinh đôi... — vẫn dùng được trong  loc )"))
    an = {"py_int", "py_float", "py_complex", "py_fraction", "py_mpf", "py_sympy", "py_decimal", "diem_luoi",
          "moi_phuc", "ton_tai_vc"}
    mu = [(k, v) for k, v in sorted(cnt.items(), key=lambda t: (-t[1], t[0])) if k not in an]
    print(dam("Nhãn (dùng trong  loc ):"))
    if _co_pandas() and mu:
        top = mu[:25]
        bang = pd.DataFrame({"nhãn": [k for k, _ in top], "số dòng": [v for _, v in top],
                             "tỉ lệ": ["%.1f%%" % (100.0 * v / n) for _, v in top],
                             "ý nghĩa": [BANG_NHAN[k][0][:60] if k in BANG_NHAN else "" for k, _ in top]})
        _in_dataframe(bang, None, can_trai=("nhãn", "ý nghĩa"))
        if len(mu) > len(top):
            print(xam("  … còn %d nhãn nữa (gõ  nhan  để xem tất cả, dùng trong  loc )" % (len(mu) - len(top))))
    else:
        parts = ["%s=%d" % (k, v) for k, v in mu]
        print(textwrap.fill("  " + "  ".join(parts), 100, subsequent_indent="  "))


def xuat_file(rows, duong_dan):
    ext = os.path.splitext(duong_dan)[1].lower()
    if _co_pandas() and ext in (".xlsx", ".html", ".md", ".csv", ".json", ".tsv", ".pkl"):
        df = tao_dataframe(rows, rut_gon=False)
        df["nhãn đầy đủ"] = [" ".join(sorted(tat_ca_nhan(r))) for r in rows]
        df["lỗi"] = [r.loi for r in rows]
        if ext == ".xlsx":
            df.to_excel(duong_dan, index=False, sheet_name="ket_qua")
        elif ext == ".html":
            df.to_html(duong_dan, index=False, border=0, na_rep="")
        elif ext == ".md":
            try:
                df.to_markdown(duong_dan, index=False)
            except ImportError:
                with open(duong_dan, "w", encoding="utf-8") as fh:
                    fh.write("| " + " | ".join(df.columns) + " |\n|" + "---|" * len(df.columns) + "\n")
                    for _, row in df.iterrows():
                        fh.write("| " + " | ".join(str(v) for v in row.tolist()) + " |\n")
        elif ext == ".csv":
            df.to_csv(duong_dan, index=False, encoding="utf-8-sig")
        elif ext == ".tsv":
            df.to_csv(duong_dan, index=False, sep="\t", encoding="utf-8-sig")
        elif ext == ".pkl":
            df.to_pickle(duong_dan)
        else:
            df.to_json(duong_dan, orient="records", force_ascii=False, indent=1)
        return len(rows)
    if ext == ".json":
        data = [dict(stt=r.stt, x=r.x_txt(), y=r.bd(), kieu=r.ten_kieu(), ton_tai=r.ton_tai, thoa=r.thoa, diem=r.loai_diem,
                     nhanh=r.nhanh, re=None if r.re != r.re else r.re, im=None if r.im != r.im else r.im,
                     nhan=sorted(tat_ca_nhan(r)), loi=r.loi or None) for r in rows]
        with open(duong_dan, "w", encoding="utf-8") as fh:
            json.dump(data, fh, ensure_ascii=False, indent=1, default=str)
    elif ext == ".csv":
        with open(duong_dan, "w", encoding="utf-8-sig", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["stt", "x", "y", "kieu", "ton_tai", "thoa", "diem", "nhanh", "re", "im", "nhan", "loi"])
            for r in rows:
                w.writerow([r.stt, r.x_txt(), r.bd(), r.ten_kieu(), r.ton_tai, r.thoa, r.loai_diem, r.nhanh,
                            r.re, r.im, " ".join(sorted(tat_ca_nhan(r))), r.loi])
    else:
        with open(duong_dan, "w", encoding="utf-8") as fh:
            for r in rows:
                fh.write("%d\t%s\t%s\t%s\t%s\n" % (r.stt, r.x_txt(), r.bd(), r.ten_kieu(), r.ton_tai))
    return len(rows)


# ===========================================================================
#  15. TRỢ GIÚP
# ===========================================================================
HELP_BAT_DAU = """
╔════════════════════════════════════════════════════════════════════════════╗
║  BẮT ĐẦU NHANH — 5 BƯỚC                                                     ║
╚════════════════════════════════════════════════════════════════════════════╝
 Chương trình này làm gì?
   Bạn đưa vào 1 HÀM (vd  y = x² − 4x + 3) và 1 DÃY GIÁ TRỊ x (vd từ -5 đến 5,
   mỗi lần nhảy 1). Chương trình tính y cho từng x, cho bạn xem, lọc, tìm
   nhỏ nhất / lớn nhất, nghiệm, giới hạn ... và cho biết mỗi kết quả là LOẠI SỐ gì.

 BƯỚC 1 — Nhập dãy x          gõ:  nhap
          Nó hỏi 3 câu (bấm Enter để giữ giá trị trong [ngoặc]):
             start = x BẮT ĐẦU từ đâu       vd  -5
             end   = x KẾT THÚC ở đâu       vd   5
             step  = mỗi lần TĂNG bao nhiêu vd   1     (0.5 hoặc 0,5 hoặc 1/2 đều được)
          Muốn không giới hạn: gõ  -inf  (âm vô cực)  hoặc  inf  (dương vô cực).

 BƯỚC 2 — Chọn hàm           gõ:  pt                 (xem danh sách có sẵn)
                                   pt 3  hoặc  pt bac2   (chọn)
                                   pt x^2 - 4x + 3        (tự gõ công thức!)
          Bất phương trình cũng được:   pt x^2 - 4x + 3 > 0

 BƯỚC 3 — Xem kết quả        gõ:  ds                 (n = trang sau, p = trang trước)
                                   ds all  /  ds 20  /  ds 5:15

 BƯỚC 4 — Lọc (chỉ xem thứ mình cần)
                              loc prime        chỉ số nguyên tố
                              loc err          chỉ các dòng bị lỗi
                              loc phuc         chỉ số phức
                              loc off          bỏ lọc

 BƯỚC 5 — Phân tích          min   max   cuctri   bbt   nghiem   bpt   gioihan 0   tiemcan

 MẸO:  • Không hiểu 1 dòng kết quả?  →  chitiet <số thứ tự>   (vd  chitiet 7)
       • Muốn xem hết các loại số lọc được?  →  nhan
       • Cần hiểu cột nào là gì?  →  help bang
       • Quên lệnh?  →  help        • Thoát  →  thoat
"""

HELP_TONG_QUAN = """
╔════════════════════════════════════════════════════════════════════════════╗
║  HƯỚNG DẪN SỬ DỤNG                                                          ║
╚════════════════════════════════════════════════════════════════════════════╝
 Mới dùng? Gõ  batdau  để xem hướng dẫn 5 bước có ví dụ.

 ── NHẬP VÀ CHỌN ─────────────────────────────────────────────────────────────
   nhap                   nhập lại start / end / step (từng câu hỏi)
   dat start -5           đổi riêng một giá trị (start | end | step)
   pt                     xem danh sách hàm có sẵn
   pt 3 | pt bac2         chọn hàm theo số hoặc tên
   pt x^2 - 4x + 3        gõ công thức mới;  pt x^2-4x+3 > 0  là bất phương trình
   chay                   tính lại (thường tự chạy sau mỗi thay đổi)

 ── XEM ──────────────────────────────────────────────────────────────────────
   ds                     xem bảng kết quả (n = trang sau, p = trang trước)
   ds all | ds 20 | ds 5:15 | ds -10     tất cả | 20 dòng đầu | dòng 5→15 | 10 dòng cuối
   chitiet 7              soi KỸ dòng số 7: mọi loại số, thừa số, thập phân tuần hoàn ...
   kieu                   thống kê: có bao nhiêu số nguyên, phân số, phức, ERR ...

 ── LỌC ──────────────────────────────────────────────────────────────────────
   loc <điều kiện>        vd  loc prime   |   loc int and even   |   loc complex and re>0
   loc off                bỏ lọc
   nhan                   danh sách đầy đủ MỌI loại số có thể lọc (chia theo nhóm)

 ── PHÂN TÍCH ────────────────────────────────────────────────────────────────
   min | max              giá trị nhỏ nhất / lớn nhất và x tương ứng
   bbt                    BẢNG BIẾN THIÊN (x, f'(x), f(x), ↗ ↘, cực trị, tiệm cận)
   cuctri                 cực đại, cực tiểu (kể cả vị trí chính xác)
   nghiem                 nghiệm của f(x)=0, kể cả nghiệm phức
   bpt                    TẬP NGHIỆM của bất phương trình, vd (-∞; 1) ∪ (3; +∞)
   gioihan 2 | gioihan inf   giới hạn khi x tiến tới 2 / vô cực
   tiemcan                tiệm cận đứng, ngang, xiên

 ── KHÁC ─────────────────────────────────────────────────────────────────────
   cauhinh                xem / đổi cài đặt (độ chính xác, chế độ số thực/phức ...)
   manhinh                xem số cột/hàng terminal, bit mỗi dòng, thước kẻ kiểm tra
   ve                     vẽ lại bảng vừa xem cho vừa cỡ cửa sổ mới (khi bạn kéo to/nhỏ cửa sổ)
   xuat ketqua.xlsx       lưu bảng ra file (.xlsx .csv .json .html .md .txt)
   thuvien                xem thư viện đã cài      vd  → ví dụ nhanh      thoat → thoát

 ── CHỦ ĐỀ CHI TIẾT:  gõ  help <tên> ──────────────────────────────────────────
   bang  đọc từng cột của bảng      mien  cách nhập start/end/step, vô cực
   pt    cách viết công thức        bpt   bất phương trình
   kieu  các loại số                loc   cách lọc, nhiều ví dụ
   ham   danh sách hàm toán         hang  hằng số (π, e, i ...)
   phantich  các lệnh phân tích     cauhinh  cài đặt         backend  3 cách tính
"""

HELP_BANG = """
ĐỌC BẢNG KẾT QUẢ — từng cột có nghĩa là gì
  Ví dụ một bảng:

    #  │  x │ y = f(x)  │ kiểu          │ ∃  │ thỏa │ điểm   │ đặc điểm
   ────┼────┼───────────┼───────────────┼────┼──────┼────────┼──────────────
    1  │ -1 │ 8         │ nguyên dương  │ ∃  │  ✓   │        │ hợp số, chẵn
    2  │  1 │ 1/3 ≈ 0.33│ phân số dương │ ∃  │  ✗   │        │ TP tuần hoàn
    3  │  0 │ ERR: chia cho 0 │ ERR     │ ∄  │  –   │        │
    4  │ +∞ │ +∞        │ +∞            │ ∃∞ │      │ biên ∞ │ [lim]

  #          số thứ tự dòng (dùng cho lệnh  chitiet <số> ).
  x          giá trị x đưa vào hàm.
  y = f(x)   kết quả tính được. Số phức viết dạng  a + bi.  Lỗi viết  ERR: lý do.
             Với bất phương trình, y là  VT − VP  (vế trái trừ vế phải).
  kiểu       y thuộc LOẠI SỐ nào (nguyên dương, nguyên âm, số 0, phân số, vô tỉ, thuần ảo,
             phức Gauss, phức, +∞, -∞, ∞ phức, NaN, ERR). Dấu ≈ ở đầu = máy chỉ làm tròn
             nên phân loại là "gần đúng" (vd sin(π) ≈ 1.2e-16 được coi là ≈ số 0).
  ∃          ∃   có giá trị hữu hạn.
             ∃∞  có giá trị nhưng bằng ±∞.
             ∄   KHÔNG tồn tại (lỗi như chia cho 0, căn số âm trong chế độ thực ...).
  thỏa       chỉ hiện khi bạn nhập bất phương trình hoặc phương trình:
             ✓ = x này thỏa      ✗ = không thỏa      – = không xác định (ERR)
  điểm       lưới = điểm bình thường theo start/end/step
             biên ∞ = dòng GIỚI HẠN khi x→±∞
             tiệm cận = điểm rất xa (±100, ±1000 ...) để thấy xu hướng
  đặc điểm   vài tính chất nổi bật: nguyên tố, chính phương, Fibonacci, chẵn/lẻ, |z|=1 ...
             Muốn xem ĐẦY ĐỦ mọi tính chất của một dòng:  chitiet <#>

  Màu sắc: xanh lá = số nguyên, xanh dương nhạt = phân số, tím = số phức, vàng = ∞, đỏ = lỗi.
"""

HELP_MIEN = """
NHẬP MIỀN  start / end / step
  start = x bắt đầu     end = x kết thúc     step = bước nhảy (luôn hiểu là số dương)
  Ví dụ  start=0, end=2, step=0.5   →   x = 0, 0.5, 1, 1.5, 2

  Bạn có thể gõ:   số (3, -2.5, 0,5)   phân số (1/3)   biểu thức (pi/2, sqrt(2), 2*pi)
                   vô cực:  -inf  inf  +inf  ∞  -∞

  KHI CÓ VÔ CỰC (vd start=-inf, end=inf):
    Không thể liệt kê vô hạn số, nên chương trình làm 3 việc:
     1. Liệt kê x trong một "cửa sổ" quanh 0 (mặc định từ -20 đến 20; đổi bằng  cauhinh cua_so_vo_cuc 50).
     2. Thêm dòng 'biên ∞' = GIỚI HẠN của hàm khi x→-∞ và x→+∞ (tính bằng sympy hoặc mpmath).
     3. Thêm vài điểm rất xa ±100, ±1000, ... ±10^12 (dòng 'tiệm cận') để thấy hàm tiến về đâu.
        (tắt bằng  cauhinh diem_tiem_can off)

  start > end → chạy ngược từ lớn xuống nhỏ.
  Lưới được tính bằng phân số nên 0.1 + 0.2 chính xác là 0.3 (không bị lỗi làm tròn).
"""

HELP_PT = """
VIẾT PHƯƠNG TRÌNH / HÀM / BẤT PHƯƠNG TRÌNH
  CÁCH 1 — gõ thẳng khi đang chạy:      pt x^2 - 4x + 3
  CÁCH 2 — viết sẵn trong file code (khu vực ██ KHU VỰC NHẬP PHƯƠNG TRÌNH ██ đầu file):
              dang_ky_bieu_thuc("ten_cua_ban", "x^2 - 4x + 3", "mô tả")
           hoặc dùng hàm Python:
              @dang_ky("ten")
              def f(x):  return x*x - 1        (trả về list nếu mỗi x có nhiều giá trị)
           rồi đặt  PHUONG_TRINH_HIEN_TAI = "ten_cua_ban"  để chọn làm mặc định.

  VIẾT TOÁN HỌC TỰ NHIÊN:
      2x        nhân ngầm        2(x+1)    (x+1)(x-1)
      x^2       mũ               √x  ∛x    căn          |x - 2|   trị tuyệt đối
      n!        giai thừa        π  e  i   hằng số      ∞         vô cực
      ln(x)  lg(x)  log(x, 2)    logarit (ln: tự nhiên, lg: cơ số 10, log(x,2): cơ số 2)
      sin(x) cos(x) tan(x) asin(x) ...      sinh  cosh  gamma(x)  zeta(x)  besselj(0,x) ...
      a if điều_kiện else b                 hàm nhiều khúc
      pm(sqrt(x))                           hàm hai trị ±√x  (mỗi x ra 2 dòng)
      sigma(lambda k: 1/k**2, 1, x)         tổng        tich(f, a, b)      tích
      tich_phan(lambda t: exp(-t*t), 0, x)  tích phân   dao_ham(lambda t: t*sin(t), x)   đạo hàm
      gioi_han(lambda t: sin(t)/t, x)       giới hạn

  3 DẠNG NHẬP:
      f(x)                    HÀM          → tính y = f(x)
      VT = VP                 PHƯƠNG TRÌNH → y = VT − VP, cột 'thỏa' ✓ khi bằng 0, lệnh  nghiem  giải
      VT < VP  (<= > >= !=)   BẤT PHƯƠNG TRÌNH → cột 'thỏa' ✓/✗, lệnh  bpt  cho tập nghiệm
  Biến là  x  (hoặc t, z, n nếu biểu thức chỉ có đúng 1 biến).
  Gõ sai tên hàm? Chương trình sẽ gợi ý tên đúng.
"""

HELP_BBT = """
BẢNG BIẾN THIÊN  (lệnh  bbt)
  Lập bảng biến thiên của hàm đang chọn trên miền start..end (kể cả khi có ±∞):

     x     │ -∞       -1        1        +∞
     ──────┼──────────────────────────────────
     f'(x) │      +    0    -    0    +
     ──────┼──────────────────────────────────
     f(x)  │          2                    +∞
           │      ↗        ↘        ↗
           │ -∞                -2

  • Dòng x:     các điểm quan trọng: hai đầu miền, điểm dừng (f'=0), cực điểm, biên miền xác định.
  • Dòng f'(x): dấu của đạo hàm trên mỗi khoảng (+, -, 0 ở điểm dừng, ‖ nếu không xác định).
  • Dòng f(x):  ↗ đồng biến, ↘ nghịch biến; giá trị ở mỗi điểm (cao = cực đại, thấp = cực tiểu);
                ±∞ là giới hạn ở đầu mút.  Tiệm cận đứng hiện là  ‖  với giới hạn hai phía.
  • ////       khoảng hàm không xác định (trong số thực), ví dụ ln(x) với x ≤ 0.
  • ○           lỗ thủng (hàm không xác định tại điểm đó nhưng có giới hạn).
  Dưới bảng có: khoảng đồng biến / nghịch biến, cực đại, cực tiểu, tiệm cận đứng.
  Thử:  pt x^3 - 3x  →  bbt        pt (x^2+1)/(x-2)  →  bbt        pt ln(x)  →  bbt
  Muốn bảng chi tiết hơn trên miền hữu hạn:  dat start -5 ;  dat end 5  rồi  bbt.
  (Bất phương trình thì dùng lệnh  bpt.)
"""

HELP_BPT = """
BẤT PHƯƠNG TRÌNH (bpt)
  Gõ bất phương trình như viết trên giấy:
      pt x^2 - 4x + 3 > 0          so sánh thường:  <  <=  >  >=  !=  (hoặc ≤ ≥ ≠)
      pt 1 < x^2 <= 9              bất phương trình kép (chuỗi)
      pt |x - 1| < 2               có trị tuyệt đối
      pt (x-1)/(x+2) <= 0          có phân thức
      pt sqrt(x+1) >= x - 1        có căn
      pt lg(x-1) >= 1              có logarit
      pt x^2 - 1 >= 0 and x < 3    HỆ: cả hai cùng đúng   (dùng  and  hoặc  "và")
      pt x < -2 or x^2 > 9         HOẶC: một trong hai đúng (dùng  or  hoặc  "hoặc")
      pt not (x > 3)               phủ định
      pt x^2 = 4                   phương trình (dấu =)

  KẾT QUẢ:
    • Bảng có thêm cột  thỏa :  ✓ thỏa   ✗ không thỏa   – không xác định (ERR)
    • Cột y hiển thị  VT − VP  (dương: vế trái lớn hơn).
    • Lệnh  bpt   → TẬP NGHIỆM, ví dụ   x ∈ (-∞; 1) ∪ (3; +∞)
                    gồm kết quả CHÍNH XÁC (sympy) và kết quả theo lưới (biên tinh chỉnh).
                    Dấu ( ) = biên không lấy,  [ ] = lấy biên,  {a} = chỉ 1 điểm.
    • Lệnh  nghiem → các điểm BIÊN (nơi VT = VP).
    • Lọc nhanh:  loc thoa   (chỉ điểm thỏa)     loc sai   (chỉ điểm không thỏa)
  LƯU Ý:
    • Số phức không so sánh được → dòng đó là ERR (bất đẳng thức chỉ có nghĩa trên ℝ).
    • Với số thực dấu phẩy động, hai số chênh nhau < dung_sai (1e-12) được coi là BẰNG.
    • Tại ±∞ cột thỏa cho biết xu hướng (x rất lớn thì đúng hay sai).
"""

HELP_KIEU = """
CÁC LOẠI SỐ  (cột 'kiểu')  —  gõ  nhan  để xem mọi nhãn lọc được

  SỐ THỰC
   ├─ SỐ NGUYÊN (ℤ):  số 0 | nguyên dương | nguyên âm
   │     chẵn/lẻ · nguyên tố · hợp số · bán nguyên tố · chính phương · lập phương · lũy thừa 2^k
   │     Fibonacci · Lucas · Catalan · tam giác · hoàn hảo · số dư/thiếu · đối xứng · Harshad
   │     Armstrong · hạnh phúc · Mersenne · Fermat · sinh đôi · Sophie Germain · ...
   ├─ HỮU TỈ KHÔNG NGUYÊN (phân số):  phân số dương | phân số âm
   │     đơn vị 1/n · thực sự/không thực sự · thập phân hữu hạn · thập phân tuần hoàn · nhị phân
   └─ VÔ TỈ:  vô tỉ (chắc chắn) | vô tỉ? (rất có thể)
         vô tỉ bậc 2 (√2, φ) · bội của π · đại số · siêu việt

  SỐ PHỨC (ℂ)   a + bi với b ≠ 0
     thuần ảo (a=0) · phức Gauss (a,b nguyên) · phức hữu tỉ · phức thường
     |z|=1 · căn của 1 · Eisenstein · nguyên tố Gauss · góc phần tư I–IV · |z| nguyên

  ĐẶC BIỆT:   +∞   -∞   ∞ phức   NaN (không phải số)   ERR (tính lỗi)
  VÀ:         ∃ / ∃∞ / ∄ (tồn tại hay không)   ✓ / ✗ (thỏa hay không)

  Dấu ≈: máy chỉ có số gần đúng nên đã làm tròn theo dung sai. Muốn chắc chắn tuyệt đối:
         cauhinh backend sym    (sympy: biết CHẮC số nào hữu tỉ / vô tỉ / đại số / siêu việt).
  Chế độ số (cauhinh che_do):  thuc = chỉ số thực | tu_dong = lỗi miền thì sang phức | phuc = luôn phức
"""

HELP_HANG = """
HẰNG SỐ:  pi  e  tau (=2π)  phi (tỉ lệ vàng)  i hoặc j (đơn vị ảo)  inf  nan
          euler_gamma  catalan  glaisher  khinchin  apery
Số thập phân trong công thức (0.1) được hiểu CHÍNH XÁC là 1/10.
Phép chia số nguyên là chính xác:  1/3 là phân số 1/3,  4/2 là số nguyên 2.
"""

HELP_LOC = """
LỌC KẾT QUẢ   loc <điều kiện>     (loc off để bỏ lọc)
  Điều kiện = tên loại số, ghép bằng  and (và)  or (hoặc)  not (không), hoặc so sánh.
  Gõ  nhan  để xem TẤT CẢ tên loại số (có cả tên tiếng Anh).

  VÍ DỤ ĐƠN GIẢN
     loc prime                      số nguyên tố
     loc even                       số chẵn           (loc le: số lẻ)
     loc frac                       phân số
     loc complex                    số phức           (loc imag: thuần ảo)
     loc err                        các dòng lỗi      (loc not err: bỏ dòng lỗi)
     loc thoa                       các điểm thỏa bất phương trình
  GHÉP ĐIỀU KIỆN
     loc int and even               số nguyên chẵn
     loc prime or square            nguyên tố HOẶC chính phương
     loc int and not prime          số nguyên không phải nguyên tố
     loc complex and re > 0         số phức có phần thực dương
     loc complex and goc2           số phức ở góc phần tư II
  THEO GIÁ TRỊ x, y
     loc -3 <= x <= 3 and y > 0     x trong [-3, 3] và y dương
     loc y % 3 == 0                 y chia hết cho 3
     loc isclose(y, 1)              y gần bằng 1
     loc abs(y) < 1 and frac        phân số có |y| < 1
     loc kieu == 'vô tỉ'            theo tên kiểu hiển thị trong bảng
  LOẠI SỐ NÂNG CAO
     loc semiprime                  bán nguyên tố (tích 2 số nguyên tố)
     loc twin_prime                 nguyên tố sinh đôi
     loc palindrome                 số đối xứng (121, 1331 ...)
     loc harshad                    chia hết cho tổng chữ số
     loc repeating                  phân số thập phân tuần hoàn
     loc gaussian_prime             nguyên tố Gauss
  BIẾN dùng được:  x  y  re (phần thực)  im (phần ảo)  mod (|z|)  arg (góc)  stt (số thứ tự)
                   kieu (tên kiểu)  diem (loại điểm)  nhanh (nhánh hàm đa trị)
  HÀM dùng được:   abs round floor ceil sqrt sin cos log exp isclose isnan isinf gcd ...
"""

HELP_PHANTICH = """
CÁC LỆNH PHÂN TÍCH
  min / max [y|re|im|abs|arg]
        Giá trị nhỏ / lớn nhất. Với số phức dùng  min abs  (so sánh theo độ dài |z|).
        Có báo "cận" nếu hàm chỉ tiến tới giá trị đó ở vô cực mà không đạt được.
  cuctri
        Cực đại ▲ / cực tiểu ▼: (1) tìm trên lưới, (2) tinh chỉnh chính xác hơn,
        (3) giải f'(x)=0 bằng sympy rồi xét f'' để biết cực đại hay cực tiểu.
  nghiem
        Nghiệm thực (chỗ hàm đổi dấu) và TOÀN BỘ nghiệm phức của f(x) = 0.
        Với bất phương trình: các điểm biên.
  bbt
        Tập nghiệm của bất phương trình (xem  help bpt ).
  gioihan x0
        Giới hạn trái / phải / hai phía khi x→x0;  x0 có thể là inf hoặc -inf.
        Cho biết có phải tiệm cận đứng hay "lỗ thủng" (hàm lỗi tại x0 nhưng có giới hạn).
  tiemcan
        Tiệm cận đứng (x = a), ngang (y = b), xiên (y = ax + b).
  chitiet <#>
        Soi MỘT dòng: kiểu, nhãn, phân tích thừa số, thập phân tuần hoàn, dạng cực của số phức...
"""

HELP_CAUHINH = """
CÀI ĐẶT   cauhinh                   xem tất cả
          cauhinh <tên> <giá trị>   đổi một cài đặt, vd  cauhinh dps 80
  Hay dùng:
    backend  py | mp | sym      cách tính (xem  help backend )
    che_do   thuc | tu_dong | phuc
               thuc    = chỉ số thực (sqrt(-1) là lỗi)
               tu_dong = số thực, nếu ngoài miền thì tự sang số phức (sqrt(-1) = i)
               phuc    = luôn tính trong số phức
    dps 50                      số chữ số chính xác (cho mp / sym)
    dung_sai 1e-12              hai số lệch nhau ít hơn mức này thì coi là BẰNG
    cua_so_vo_cuc 20            nửa độ rộng vùng liệt kê khi miền có ∞
    diem_tiem_can on|off        thêm các điểm ±10^k hay không
    so_chu_so 12                số chữ số khi in số thực
    kich_thuoc_trang 40         số dòng mỗi trang      cot_dac_diem on|off   mau on|off
    dung_pandas on|off          in bảng / thống kê bằng pandas (cần pip install pandas)
    an_toan on|off              on (mặc định): biểu thức chỉ được dùng phép toán và hàm toán, chặn module/thuộc tính/vòng lặp
    thoi_gian_chay_toi_da 600   giây tối đa cho cả lần chạy lưới (0 = không giới hạn)
    rong 80 | rong 0 (auto)     ép số cột màn hình / trả về tự đo      hang 30   ép số hàng
    tu_ve_lai on|off            tự vẽ lại bảng khi cửa sổ đổi cỡ       trang_tu_dong on|off
    log_mac_dinh e | 10         log(x) một tham số là ln hay lg
"""

HELP_BACKEND = """
3 CÁCH TÍNH  (cauhinh backend ...)
  py   (mặc định) nhanh nhất. Số nguyên và phân số chính xác tuyệt đối; số thực dùng float
       nên có sai số nhỏ (dấu ≈). Số quá lớn tự chuyển sang mpmath.
  mp   dùng mpmath với 'dps' chữ số (mặc định 50): sai số cực nhỏ (sin(π) ≈ 1e-50 thay vì 1e-16).
  sym  dùng sympy, kết quả dạng CHÍNH XÁC:  sqrt(3)/2,  pi/6,  1/2 + sqrt(3)*I/2.
       Biết CHẮC số nào hữu tỉ / vô tỉ / đại số / siêu việt. Chậm hơn → nên dùng lưới nhỏ.
"""

HELP_VIDU = """
VÍ DỤ NHANH (gõ lần lượt từng dòng)
  1) Parabol, xem cực trị và nghiệm
        nhap                 → start -5, end 5, step 1
        pt x^2 - 4x + 3
        ds
        cuctri
        nghiem
  2) Bất phương trình
        pt x^2 - 4x + 3 > 0
        ds                   (cột thỏa ✓/✗)
        bpt                  → x ∈ (-∞; 1) ∪ (3; +∞)
  3) Tìm số nguyên tố do x^2 + x + 41 sinh ra
        dat start 0 ;  dat end 60 ;  dat step 1
        pt x^2 + x + 41
        loc prime            (rồi thử  loc twin_prime )
  4) Căn bậc hai trên toàn trục, lọc số phức
        dat start -inf ; dat end inf
        pt sqrt(x)
        loc complex
  5) Hàm có tiệm cận
        pt (x^2+1)/(x-2)
        tiemcan
        gioihan 2
  6) Đa thức bậc 5 và nghiệm phức
        pt x^5 - x + 1
        nghiem
  7) Soi kỹ một số
        pt 1/x
        chitiet 3            (xem thập phân tuần hoàn, nhãn ...)
"""

_HELP_CHU_DE = {"mien": HELP_MIEN, "pt": HELP_PT, "phuongtrinh": HELP_PT, "hang": HELP_HANG,
                "kieu": HELP_KIEU, "types": HELP_KIEU, "loc": HELP_LOC, "filter": HELP_LOC,
                "phantich": HELP_PHANTICH, "cauhinh": HELP_CAUHINH, "backend": HELP_BACKEND,
                "vidu": HELP_VIDU, "vd": HELP_VIDU, "bang": HELP_BANG, "cot": HELP_BANG,
                "bbt": HELP_BBT, "bangbienthien": HELP_BBT, "bienthien": HELP_BBT, "bpt": HELP_BPT, "batdau": HELP_BAT_DAU, "start": HELP_BAT_DAU}


def in_help(chu_de=""):
    cd = chu_de.strip().lower()
    if not cd:
        print(HELP_TONG_QUAN)
        return
    if cd in ("ham", "hàm", "functions"):
        ns = xay_ns(NgCanh("py", "tu_dong"))
        ten = sorted(k for k, v in ns.items() if callable(v) and not k.startswith("_") and k not in ("Fraction", "Decimal"))
        hang = [k for k, v in ns.items() if not callable(v) and not k.startswith("_") and not isinstance(v, type(math))]
        print(dam("HÀM TOÁN CÓ SẴN (%d):" % len(ten)))
        print(textwrap.fill("  " + "  ".join(ten), 100, subsequent_indent="  "))
        print(dam("HẰNG SỐ:"), "  ".join(sorted(hang)))
        print(dam("MODULE (chỉ khi  cauhinh an_toan off ):"), "math cmath numpy(np) scipy.special(sp) mpmath(mp) sympy(sy) statistics itertools fractions decimal")
        print(xam("  Cách dùng hàm: viết như toán học, vd  sin(x)  gamma(x)  log(x, 2).  Chi tiết:  help pt   help hang"))
        return
    if cd in ("nhan", "tags", "nhãn"):
        in_bang_nhan("")
        return
    if cd in _HELP_CHU_DE:
        print(_HELP_CHU_DE[cd])
        return
    g = difflib.get_close_matches(cd, list(_HELP_CHU_DE) + ["ham", "nhan"], n=3, cutoff=0.5)
    in_canh_bao("không có chủ đề '%s'%s. Các chủ đề: bang mien pt bbt kieu loc ham hang phantich cauhinh backend vidu batdau nhan" % (
        cd, " — ý bạn là: " + ", ".join(g) if g else ""))


def in_bang_nhan(tu_khoa=""):
    tk = tu_khoa.strip().lower()
    print(dam("TẤT CẢ NHÃN DÙNG TRONG BỘ LỌC") + xam("   (tên chuẩn : ý nghĩa   | tên gọi khác)"))
    print(xam("  Dùng trực tiếp trong  loc  vd:  loc prime and even   |   loc thoa and x>0   |   loc phuc and goc2"))
    da_in = set()
    for nhom, ds_ten in NHOM_NHAN.items():
        dong = []
        for ten in ds_ten:
            if ten not in BANG_NHAN:
                continue
            mt, bd = BANG_NHAN[ten]
            da_in.add(ten)
            if tk and tk not in ten and tk not in mt.lower() and not any(tk in b.lower() for b in bd):
                continue
            nang = " ⏱" if ten in NHAN_NANG else ""
            W = rong_man_hinh()
            cot0 = 4 + 24 + 1
            phu = ("   | " + ", ".join(bd)) if (bd and W >= 100) else ""
            bo = boc_chu(mt + nang + phu, max(16, W - cot0))
            dong.append("    %-24s %s" % (ten, bo[0]) + "".join("\n" + " " * cot0 + t for t in bo[1:]))
        if dong:
            print(dam("\n " + nhom))
            print("\n".join(dong))
    con_lai = [t for t in BANG_NHAN if t not in da_in]
    for ten in con_lai:
        mt, bd = BANG_NHAN[ten]
        if tk and tk not in ten and tk not in mt.lower():
            continue
        print("    %-24s %s" % (ten, mt))
    print(xam("\n  ⏱ = nhãn 'nặng' (phải phân tích thừa số...): chỉ tính khi bạn lọc theo nó hoặc xem chi tiết."))
    print(xam("  Biến dùng chung với so sánh: x y re im mod arg kieu nhanh stt diem loi_msg thoa"))
    print(xam("  Mẹo: y % 3 == 0 (chia hết cho 3), isclose(y, 1), kieu == 'phân số dương' ... cũng dùng được."))


def in_chi_tiet(r):
    """In mọi thông tin về một dòng kết quả."""
    print(dam("═══ CHI TIẾT DÒNG #%d ═══" % r.stt))
    print("  x                = %s   %s" % (xanh_duong(r.x_txt()), xam("[loại điểm: %s]" % r.loai_diem)))
    print("  giá trị          = %s" % _mau_theo_kind(r, r.bd()))
    print("  kiểu chính       = %s       tồn tại: %s%s" % (dam(r.ten_kieu()), r.ton_tai,
          ("       thỏa: " + (xanh_la("✓ có") if r.thoa else do_("✗ không"))) if r.thoa is not None else ""))
    if r.kind != "err":
        print("  kiểu Python gốc  = %s   %s" % (r.py_type or "?", xam("(%s)" % ("chính xác tuyệt đối" if r.chinh_xac else "số dấu phẩy động / xấp xỉ"))))
    if r.ghi_chu:
        print("  ghi chú          = %s" % r.ghi_chu)
    if r.kind == "err":
        print("  lỗi              = %s   [%s]" % (do_(r.loi), r.loi_loai))
    if r.xap_xi:
        print(xam("  (≈) phân loại dựa trên dung sai %g — chuyển backend mp/sym hoặc giảm dung_sai để kiểm chứng" % CFG.dung_sai))
    if r.kind in ("int", "frac", "real", "complex"):
        if r.kind == "complex":
            print("  Re / Im          = %s  /  %s" % (dinh_dang_float(r.re, 15), dinh_dang_float(r.im, 15)))
            print("  modul |z|        = %s" % dinh_dang_float(r.modul(), 15))
            ang = r.goc()
            nd = nhan_dang_gia_tri(ang / math.pi)
            print("  argument         = %s rad  (= %s·π)" % (dinh_dang_float(ang, 15), nd or dinh_dang_float(ang / math.pi, 10)))
            print("  dạng cực         = %s·(cos θ + i sin θ)" % dinh_dang_float(r.modul(), 10))
        else:
            if r.Fre.denominator != 1 or r.kind == "frac":
                if r.kind == "frac":
                    print("  phân số chính xác= %d/%d" % (r.Fre.numerator, r.Fre.denominator))
                else:
                    print("  giá trị nhị phân = %d/%d   %s" % (r.Fre.numerator, r.Fre.denominator, xam("(đúng bằng số máy đang lưu)")))
            if r.kind == "frac":
                td, ck = bieu_dien_thap_phan(r.Fre)
                print("  thập phân        = %s%s" % (td, "   (chu kỳ dài %d)" % ck if ck else ""))
            if r.kind == "real":
                print("  giá trị số       = %s" % dinh_dang_float(r.re, 17))
                nd = nhan_dang_gia_tri(r.re)
                if nd:
                    print("  nhận dạng        = %s" % nd)
        if r.kind == "int":
            n = int(r.Fre)
            print("  số chữ số        = %d     tổng chữ số = %d" % (len(str(abs(n))), tong_chu_so(n)))
            if abs(n) < 2 ** 64:
                print("  hệ nhị phân      = %s     thập lục = %s" % (bin(n), hex(n)))
            if 1 <= n and n.bit_length() <= 64:
                pt = phan_tich_thua_so(n)
                if pt:
                    mu = {"0": "⁰", "1": "¹", "2": "²", "3": "³", "4": "⁴", "5": "⁵", "6": "⁶", "7": "⁷", "8": "⁸", "9": "⁹"}
                    ps = " · ".join("%d%s" % (p, "".join(mu[c] for c in str(e)) if e > 1 else "") for p, e in sorted(pt.items()))
                    print("  phân tích thừa số= %s%s" % (ps, "   (số nguyên tố)" if sum(pt.values()) == 1 else ""))
                    print("  số ước / tổng ước= %d / %d" % (so_uoc(n), tong_uoc(n)))
    print(dam("  NHÃN ĐANG ĐÚNG (dùng được trong  loc ):"))
    tat_ca = tat_ca_nhan(r)
    for nhom, ds_ten in NHOM_NHAN.items():
        co = [t for t in ds_ten if t in tat_ca]
        if not co:
            continue
        print("   " + xam(nhom))
        for t in co:
            print("      %-24s %s" % (t, BANG_NHAN[t][0]))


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
        self._ve_lai = None          # hàm vẽ lại bảng/kết quả vừa xem (lệnh  ve )

    # ----------------------------------------------------------- tiện ích
    def pt_nguon(self):
        if self.pt_tuy_y is not None:
            return self.pt_tuy_y
        return REGISTRY[self.ten_pt].nguon()

    def ten_hien_thi(self):
        return "«%s»" % self.pt_tuy_y if self.pt_tuy_y is not None else self.ten_pt

    def hoi(self, loi_nhac, mac_dinh):
        try:
            with khong_boc():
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
        if self.bo_loc:
            self.bo_loc = BoLoc("")
            print(xam("(đã bỏ bộ lọc cũ vì đổi phương trình)"))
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
        P = trang_dong()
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
        def ve():
            in_bang(self.xem[lo:hi])
            print(xam("— hiển thị %d–%d / %d dòng%s —" % (lo + 1, hi, n, "  (n: trang sau, p: trang trước)" if n > P else "")))
        ve()
        self._ve_lai = ve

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
        if self.can_chay() and self._co_dang_so():
            lenh_cuctri(self.ds, arg.strip().lower() or "auto")

    def _co_dang_so(self):
        """Các lệnh giải tích cần 1 hàm số; hệ bất phương trình nhiều điều kiện thì không có."""
        bt = self.ds.bt
        if bt.kieu == "bbt" and bt.hieu_nguon is None:
            in_canh_bao("đây là HỆ nhiều điều kiện nên không có một hàm số duy nhất để khảo sát. Dùng  bpt  để xem tập nghiệm, hoặc tách từng bất phương trình.")
            return False
        return True

    def l_nghiem(self, _=""):
        if not self.can_chay():
            return
        if self.ds.bt.kieu == "bbt":
            lenh_bpt(self.ds)
            if not self._co_dang_so():
                return
        lenh_nghiem(self.ds)

    def l_gioihan(self, arg):
        if not self.can_chay():
            return
        if not arg.strip():
            in_loi("gioihan <x0>   vd  gioihan 0 ;  gioihan inf ;  gioihan 1/3")
            return
        if self._co_dang_so():
            lenh_gioihan(self.ds, arg.strip())

    def l_tiemcan(self, _=""):
        if self.can_chay() and self._co_dang_so():
            lenh_tiemcan(self.ds)

    def l_bpt(self, arg=""):
        if arg.strip():                       # bpt x^2-4>0  -> chọn luôn rồi giải
            self.l_pt(arg)
        if self.can_chay():
            lenh_bpt(self.ds)

    def l_bbt(self, _=""):
        """Bảng biến thiên."""
        if self.can_chay() and self._co_dang_so():
            lenh_bang_bien_thien(self.ds)

    def l_chitiet(self, arg):
        """Soi chi tiết MỘT dòng: mọi kiểu số, nhãn, phân tích thừa số, thập phân tuần hoàn ..."""
        if not self.can_chay():
            return
        a = arg.strip().lstrip("#")
        if not a.isdigit() or not (1 <= int(a) <= len(self.ds.rows)):
            in_loi("chitiet <số thứ tự dòng>   (cột # trong bảng; vd  chitiet 12 )  — có %d dòng" % len(self.ds.rows))
            return
        in_chi_tiet(self.ds.rows[int(a) - 1])

    def l_manhinh(self, _=""):
        """Hiển thị thông số màn hình do luồng theo dõi đo, kèm thước kẻ để kiểm tra."""
        MAN_HINH.lam_moi()
        c, h = MAN_HINH.rong(), MAN_HINH.cao()
        print(dam("MÀN HÌNH") + xam("   (đo bởi luồng nền, cập nhật mỗi 0.25s và khi nhận SIGWINCH)"))
        print("  số cột (ký tự / dòng) : %s" % dam(str(c)) + xam("   %s" % ("(đang ép cứng: cauhinh rong 0 để tự đo)" if CFG.rong_man_hinh else "(tự đo)")))
        print("  số hàng               : %d" % h + xam("   → mỗi trang ds = %d dòng" % trang_dong()))
        print("  bit mỗi dòng          : %d bit  (= %d cột × 8 bit/ký tự ASCII)" % (MAN_HINH.bit_moi_dong(), c))
        print("  chế độ                : %s" % MAN_HINH.che_do())
        print("  luồng theo dõi        : %s   số lần cửa sổ đổi cỡ: %d" % (
            xanh_la("đang chạy") if MAN_HINH.dang_chay() else vang("không chạy (đo theo yêu cầu)"), MAN_HINH.so_lan_doi))
        print("  đầu ra                : %s" % ("terminal" if sys.__stdout__.isatty() else "pipe/file → dùng rong_khong_tty = %d" % CFG.rong_khong_tty))
        thuoc = "".join(str((i + 1) % 10) for i in range(c))
        chuc = "".join((str(((i + 1) // 10) % 10) if (i + 1) % 10 == 0 else " ") for i in range(c))
        print(xam(chuc))
        print(thuoc)
        print(xam("╔" + "═" * (c - 2) + "╗") if c >= 4 else "")
        print(xam("  Thước trên dài đúng %d ký tự: nếu bị xuống dòng thì terminal của bạn hẹp hơn số đo." % c))
        print(xam("  Đổi: cauhinh rong 80 (ép 80 cột) | cauhinh rong 0 (tự đo) | cauhinh tu_ve_lai on | gõ  ve  để vẽ lại."))

    def l_ve(self, _=""):
        if self._ve_lai is None:
            in_canh_bao("chưa có gì để vẽ lại. Hãy xem bảng trước (vd  ds ).")
            return
        self._ve_lai()

    def l_batdau(self, _=""):
        print(HELP_BAT_DAU)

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
        k = {"rong": "rong_man_hinh", "hang": "hang_man_hinh", "cot": "rong_man_hinh"}.get(p[0], p[0])
        if len(p) > 1 and p[1].strip().lower() in ("auto", "tu_dong", "tự_động"):
            p[1] = "0"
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
        if k in ("rong_man_hinh", "hang_man_hinh", "rong_toi_da", "rong_khong_tty"):
            MAN_HINH.lam_moi()
            print(xam("  (màn hình bây giờ: %d cột × %d hàng)" % (MAN_HINH.rong(), MAN_HINH.cao())))
        if k == "an_toan":
            if moi:
                print(xam("  biểu thức bị giới hạn ở các phép toán + hàm toán có sẵn."))
            else:
                in_canh_bao("ĐÃ TẮT chế độ an toàn: biểu thức có thể truy cập module và chạy mã Python tùy ý. CHỈ dùng với biểu thức do chính bạn viết.")
        if k == "theo_doi_man_hinh":
            MAN_HINH.bat_dau() if moi else MAN_HINH.dung()
        if k in self.TU_KHOA_TINH_LAI and CFG.tu_chay and self.chay_duoc:
            self.tinh()

    def l_xuat(self, arg):
        if not self.can_chay():
            return
        if not arg.strip():
            in_loi("xuat <tên_file>.xlsx | .csv | .json | .html | .md | .txt")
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
        for m, t in ((np, "numpy"), (sp_special, "scipy"), (mp, "mpmath"), (sy, "sympy"), (pd, "pandas")):
            print("  " + v(m, t))
        print("  Python %s" % sys.version.split()[0])
        print(xam("  Thiếu mpmath → hàm đặc biệt/giới hạn số kém;  thiếu sympy → không có giới hạn/nghiệm chính xác;  thiếu pandas → bảng in kiểu thuần, xuất file ít định dạng hơn."))

    def l_vd(self, _=""):
        in_help("vidu")

    def l_help(self, arg):
        in_help(arg)

    LENH_HIEN_THI = {"l_ds", "l_kieu", "l_bbt", "l_bpt", "l_nhan", "l_help", "l_chitiet", "l_min", "l_max", "l_minmax",
                     "l_cuctri", "l_nghiem", "l_gioihan", "l_tiemcan", "l_thongke", "l_vd", "l_batdau", "l_mien",
                     "l_pt", "l_manhinh", "l_thuvien", "l_cauhinh"}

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
        "bpt": "l_bpt", "tapnghiem": "l_bpt", "sol": "l_bpt",
        "bbt": "l_bbt", "bangbienthien": "l_bbt", "bienthien": "l_bbt", "table": "l_bbt",
        "chitiet": "l_chitiet", "info": "l_chitiet", "soi": "l_chitiet",
        "batdau": "l_batdau", "tour": "l_batdau", "start": "l_batdau",
        "manhinh": "l_manhinh", "man": "l_manhinh", "screen": "l_manhinh", "size": "l_manhinh",
        "ve": "l_ve", "redraw": "l_ve", "refresh": "l_ve",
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
        if ten != "l_ve":
            self._ve_lai = None
        try:
            with boc_stdout():
                getattr(self, ten)(arg)
        except KeyboardInterrupt:
            print(vang("\n(đã ngắt)"))
        except Exception as ex:  # noqa
            with boc_stdout():
                in_loi("lỗi không mong muốn: %s: %s" % (type(ex).__name__, ex))
            if os.environ.get("KHAO_SAT_DEBUG"):
                traceback.print_exc()
        if ten != "l_ve" and self._ve_lai is None and ten in self.LENH_HIEN_THI and not (ten == "l_pt" and arg.strip()):
            self._ve_lai = (lambda t=ten, a=arg: getattr(self, t)(a))
        return True

    def vong_lap(self):
        try:
            import readline  # noqa: F401
        except Exception:
            pass
        while True:
            if MAN_HINH.da_doi:
                MAN_HINH.da_doi = False
                if self._ve_lai is not None:
                    if CFG.tu_ve_lai:
                        print(xam("(cửa sổ đổi thành %d×%d — tự vẽ lại)" % (MAN_HINH.rong(), MAN_HINH.cao())))
                        self.thuc_thi("ve")
                    else:
                        print(xam("(cửa sổ đổi thành %d×%d — gõ  ve  để vẽ lại bảng vừa xem cho vừa cỡ mới)" % (MAN_HINH.rong(), MAN_HINH.cao())))
            try:
                with khong_boc():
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
    print(dam("═" * min(78, rong_man_hinh())))
    print(dam("  KHẢO SÁT HÀM / PHƯƠNG TRÌNH TRÊN LƯỚI   v%s") % PHIEN_BAN + xam("      gõ  help  để xem hướng dẫn"))
    thieu = [t for m, t in ((mp, "mpmath"), (sy, "sympy"), (np, "numpy")) if m is None]
    if thieu:
        print(vang("  ! chưa cài: %s — một số tính năng bị giảm (gõ  thuvien )" % ", ".join(thieu)))
    print(dam("═" * min(78, rong_man_hinh())))


def _main(argv=None):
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
    ap.add_argument("--rong", type=int, help="ép số cột của màn hình (mặc định: tự đo)")
    ap.add_argument("--hang", type=int, help="ép số hàng của màn hình")
    argv = list(sys.argv[1:] if argv is None else argv)
    gop, i = [], 0
    while i < len(argv):          # cho phép  --start -inf  (giá trị bắt đầu bằng dấu -)
        if argv[i] in ("--start", "--end", "--step", "--pt", "--loc", "--dps") and i + 1 < len(argv) and not argv[i + 1].startswith("--"):
            gop.append(argv[i] + "=" + argv[i + 1])
            i += 2
        else:
            gop.append(argv[i])
            i += 1
    a = ap.parse_args(gop)

    if a.khong_mau:
        CFG.mau = False
    if a.rong:
        CFG.rong_man_hinh = a.rong
    if a.hang:
        CFG.hang_man_hinh = a.hang
    MAN_HINH.lam_moi()
    MAN_HINH.bat_dau()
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
    print("PT hiện tại: %s   — gõ  pt  để xem/đổi,  batdau  để xem hướng dẫn 5 bước,  help  để xem mọi lệnh." % dam(ph.ten_hien_thi()))
    ph.l_nhap()
    if not ph.chay_duoc and ph.ds is None:
        pass
    else:
        ph.l_ds("")
    ph.vong_lap()
    return 0


def main(argv=None):
    """Điểm vào: bọc mọi đầu ra theo độ rộng cửa sổ; luồng theo dõi màn hình dừng khi thoát."""
    try:
        with boc_stdout():
            return _main(argv)
    finally:
        MAN_HINH.dung()


if __name__ == "__main__":
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        print()
        sys.exit(130)
