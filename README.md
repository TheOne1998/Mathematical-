# 🧮 Khảo Sát Hàm Số & Phương Trình Trên Lưới Giá Trị (`ham_khao_sat.py`)

Một công cụ dòng lệnh (CLI & REPL tương tác) mạnh mẽ viết bằng Python để **tính toán, phân loại kiểu số, lọc dữ liệu và phân tích giải tích** (cực trị, nghiệm thực/phức, giới hạn, tiệm cận) cho bất kỳ hàm số hoặc phương trình nào trên một lưới giá trị tùy chỉnh — hỗ trợ đầy đủ từ số nguyên chính xác tuyệt đối, phân số, số thực, số phức cho đến vô cực ($\pm\infty$).

---

## 📑 Mục Lục
1. [Tính năng nổi bật](#-tính-năng-nổi-bật)
2. [Cài đặt & Thư viện](#-cài-đặt--thư-viện)
3. [Cách sử dụng nhanh (CLI & REPL)](#-cách-sử-dụng-nhanh-cli--repl)
4. [Thêm & Đăng ký phương trình của riêng bạn](#-thêm--đăng-ký-phương-trình-của-riêng-bạn)
5. [Cú pháp viết toán học tự nhiên](#-cú-pháp-viết-toán-học-tự-nhiên)
6. [Hệ thống Miền giá trị & Xử lý Vô cực ($\pm\infty$)](#-hệ-thống-miền-giá-trị--xử-lý-vô-cực-pminfty)
7. [Phân loại Kiểu số & Cột Tồn tại ($\exists / \nexists$)](#-phân-loại-kiểu-số--cột-tồn-tại-exists--nexists)
8. [Hệ thống Bộ lọc (Filter) thông minh](#-hệ-thống-bộ-lọc-filter-thông-minh)
9. [Các công cụ Phân tích Giải tích](#-các-công-cụ-phân-tích-giải-tích)
10. [Bảng tổng hợp Lệnh trong chế độ tương tác (REPL)](#-bảng-tổng-hợp-lệnh-trong-chế-độ-tương-tác-repl)
11. [Ba Backend tính toán (`py`, `mp`, `sym`)](#-ba-backend-tính-toán-py-mp-sym)
12. [Cấu hình tùy chỉnh (`CauHinh`)](#-cấu-hình-tùy-chỉnh-cauhinh)
13. [Thư viện Hàm số & Hằng số tích hợp sẵn](#-thư-viện-hàm-số--hằng-số-tích-hợp-sẵn)
14. [Ví dụ thực chiến](#-ví-dụ-thực-chiến)

---

## ✨ Tính năng nổi bật

* **Chính xác tuyệt đối không sai số tích lũy:** Lưới điểm chạy bằng `Fraction` (phân số). Bước nhảy `0.1` đi từ `0` đến `1` sẽ cho đúng `0.1, 0.2, 0.3` chứ không bao giờ bị lỗi `0.30000000000000004`. Phép chia nguyên như `1/3` được giữ nguyên dạng phân số.
* **Hỗ trợ miền vô cực (`-inf` đến `+inf`):** Tự động tạo cửa sổ lưới quanh gốc tọa độ, chèn thêm các mốc tiệm cận ($\pm 10^k$) và tự động tính **giới hạn tại $\pm\infty$** bằng giải tích (SymPy) hoặc số học độ chính xác cao (mpmath).
* **Viết toán học tự nhiên:** Hỗ trợ nhân ngầm (`2x`, `2(x+1)`), lũy thừa `^`, ký hiệu Unicode (`√x`, `∛x`, `|x|`, `π`, `∞`, `²`, `³`, `n!`), phương trình hai vế (`x^2 = 2x + 3`), hàm từng khúc (`if...else`), và hàm đa trị (`pm(sqrt(x))` trả về cả 2 nhánh $\pm\sqrt{x}$).
* **Nhận diện & Phân loại Kiểu số sâu sắc:** Tự động gắn hơn 50 nhãn cho mỗi kết quả: số nguyên dương/âm, số 0, phân số, vô tỉ, thuần ảo, số nguyên Gauss ($a+bi$), số nguyên tố, hợp số, số chính phương, lập phương, số hoàn hảo, dãy Fibonacci, số tam giác, lũy thừa của 2, điểm nằm trên đường tròn đơn vị ($|z|=1$), v.v.
* **Bộ lọc biểu thức Logic siêu mạnh:** Lọc kết quả ngay lập tức bằng ngôn ngữ tự nhiên kết hợp toán học, ví dụ: `loc prime and x > 10`, `loc complex and re > 0`, `loc not err`.
* **Phân tích giải tích tự động:** Tìm Min/Max toàn cục, cực trị địa phương (kết hợp tối ưu hóa liên tục & giải đạo hàm $f'(x)=0$), giải toàn bộ nghiệm thực & nghiệm phức, tính giới hạn trái/phải, phát hiện "lỗ thủng" khử được và tìm đủ 3 loại tiệm cận (đứng, ngang, xiên).
* **Xuất dữ liệu đa định dạng:** Xuất kết quả (hoặc tập kết quả đang lọc) ra file `.csv`, `.json`, hoặc `.txt`.

---

## 📦 Cài đặt & Thư viện

Chương trình chỉ cần **Python 3.8+** là chạy được ngay (không bắt buộc cài thêm gì). Tuy nhiên, để mở khóa toàn bộ sức mạnh giải tích, độ chính xác cao và các hàm đặc biệt, bạn nên cài đặt các thư viện khoa học sau:

```bash
pip install numpy scipy mpmath sympy
```

| Thư viện | Vai trò trong chương trình | Nếu thiếu thư viện này? |
| :--- | :--- | :--- |
| **`mpmath`** | Backend `mp` (độ chính xác tùy ý), hàm đặc biệt (Gamma, Bessel, Zeta, Lambert W...), tính giới hạn/tích phân/đạo hàm số, nhận dạng hằng số ($\pi, e, \sqrt{2}$). | Mất backend `mp`, giảm độ chính xác giới hạn số và thiếu một số hàm đặc biệt. |
| **`sympy`** | Backend `sym` (tính toán ký hiệu chính xác tuyệt đối), chứng minh số vô tỉ, giải chính xác $f'(x)=0$, tìm toàn bộ nghiệm phức, tính giới hạn giải tích. | Mất backend `sym`, chỉ giải nghiệm/cực trị bằng phương pháp số. |
| **`scipy`** | Tối ưu hóa liên tục chính xác cao (`minimize_scalar`) khi tìm cực trị, tính tích phân dự phòng. | Tự động chuyển sang thuật toán tìm kiếm lát cắt vàng (Golden-section search) thuần Python. |
| **`numpy`** | Hỗ trợ các kiểu dữ liệu mảng/số của NumPy nếu người dùng tự viết hàm Python. | Không ảnh hưởng đến các tính năng lõi. |

> **Lưu ý:** Thiếu bất kỳ thư viện nào chương trình cũng **tự động giảm cấp tính năng một cách mượt mà** chứ không bao giờ báo lỗi dừng đột ngột. Gõ lệnh `thuvien` trong chương trình để kiểm tra trạng thái cài đặt.

---

## 🚀 Cách sử dụng nhanh (CLI & REPL)

### 1. Chế độ tương tác (REPL) — Khuyên dùng
Chạy trực tiếp file Python:
```bash
python ham_khao_sat.py
```
Chương trình sẽ hỏi `start`, `end`, `step` (bấm `Enter` để dùng giá trị mặc định), tính toán phương trình hiện tại, in bảng kết quả và mở dấu nhắc lệnh `»` để bạn thao tác phân tích, lọc, đổi hàm... Gõ `help` bất cứ lúc nào để xem hướng dẫn.

### 2. Chế độ dòng lệnh một lần (CLI Flags)
Phù hợp để chạy nhanh, viết script tự động hoặc xuất dữ liệu:

```bash
# Khảo sát hàm bậc 2 trên đoạn [-5, 5] với bước 0.5
python ham_khao_sat.py --pt "x**2 - 4" --start -5 --end 5 --step 0.5

# Khảo sát căn bậc 2 từ -∞ đến +∞, chỉ lọc các giá trị phức và chạy chuỗi lệnh phân tích
python ham_khao_sat.py --pt "sqrt(x)" --start -inf --end inf --step 1 \
                       --loc "phuc" --lenh "ds all" "kieu" "cuctri"

# Dùng backend SymPy chính xác tuyệt đối với 50 chữ số thập phân
python ham_khao_sat.py --pt "sin(x)" --start 0 --end "pi" --step "pi/6" \
                       --backend sym --dps 50 --lenh "ds all"
```

**Danh sách tham số CLI:**
* `--start <val>`, `--end <val>`, `--step <val>`: Thiết lập miền khảo sát.
* `--pt <tên | số_thứ_tự | biểu_thức>`: Chọn phương trình có sẵn hoặc truyền thẳng biểu thức.
* `--backend <py | mp | sym>`: Chọn bộ máy tính toán.
* `--che-do <thuc | tu_dong | phuc>`: Chọn chế độ miền giá trị.
* `--dps <số_nguyên>`: Số chữ số thập phân có nghĩa (cho backend `mp` và `sym`).
* `--loc <biểu_thức_lọc>`: Áp dụng bộ lọc ngay khi chạy.
* `--lenh <lệnh_1> <lệnh_2> ...`: Thực thi tuần tự các lệnh REPL rồi thoát.
* `--khong-nhap`: Bỏ qua bước hỏi `start/end/step`, dùng ngay giá trị mặc định trong cấu hình.
* `--khong-mau`: Tắt tô màu ANSI trên terminal.

---

## ✍️ Thêm & Đăng ký phương trình của riêng bạn

Bạn có **2 cách** để đưa hàm số/phương trình vào chương trình:

### Cách 1: Nhập trực tiếp lúc đang chạy (Nhanh)
Tại dấu nhắc `»`, gõ lệnh `pt` kèm biểu thức:
```text
» pt x^3 - 3x + 1
» pt sin(x) = x/2
```

### Cách 2: Lưu cố định trong mã nguồn (Cho các hàm phức tạp)
Mở file `ham_khao_sat.py`, kéo xuống phần **`KHU VỰC NHẬP PHƯƠNG TRÌNH (SỬA Ở ĐÂY)`** (được đánh dấu khung `████` rất rõ):

1. **Đăng ký dạng biểu thức chuỗi:**
   ```python
   dang_ky_bieu_thuc("ten_ham", "2x^2 - 3x + 1", "Mô tả ngắn gọn về hàm")
   ```
2. **Đăng ký bằng hàm Python thuần túy (dùng decorator `@dang_ky`):**
   Cho phép dùng vòng lặp, biến cục bộ, thư viện ngoài, hoặc trả về một `list`/`tuple` nếu là hàm đa trị:
   ```python
   @dang_ky("ham_tuy_chinh", "Hàm chia nhánh phức tạp và đa trị")
   def ham_cua_toi(x):
       if x == 0:
           return 0
       if x < 0:
           return [math.log(-x), -math.log(-x)]  # Trả về 2 dòng kết quả tại x
       return math.sin(x) / x
   ```
3. **Đặt làm phương trình mặc định khi khởi động:**
   Sửa dòng:
   ```python
   PHUONG_TRINH_HIEN_TAI = "ten_ham"
   ```

---

## 📐 Cú pháp viết toán học tự nhiên

Trình biên dịch AST tích hợp sẵn giúp bạn viết biểu thức gần giống hệt như viết trên giấy, đồng thời đảm bảo an toàn (sandboxed):

* **Biến số:** Mặc định là `x` (cũng tự động nhận diện `t`, `z`, `n` nếu biểu thức chỉ chứa duy nhất 1 biến đó).
* **Nhân ngầm (Implicit Multiplication):**
  * `2x` $\rightarrow$ `2*x`
  * `2(x + 1)` $\rightarrow$ `2*(x + 1)`
  * `(x + 1)(x - 1)` $\rightarrow$ `(x + 1)*(x - 1)`
  * `2pi` $\rightarrow$ `2*pi`
  *(Lưu ý: Hàm số vẫn cần ngoặc đơn, ví dụ viết `sin(x)` chứ không viết `sin x`).*
* **Ký hiệu toán học Unicode & Viết tắt:**
  * Lũy thừa: `x^2`, `x**2`, `x²`, `x³`, `x⁴`, `x⁻¹`
  * Căn thức: `√x` (`sqrt(x)`), `∛x` (`cbrt(x)`), `root(x, n)` (căn bậc $n$)
  * Trị tuyệt đối: `|x - 2|` $\rightarrow$ `abs(x - 2)` *(lưu ý: không lồng dấu `|...|` bên trong nhau, hãy dùng `abs()` nếu lồng)*.
  * Giai thừa: `x!`, `(x + 1)!` $\rightarrow$ `factorial(...)` (tự động mở rộng sang hàm Gamma $\Gamma(x+1)$ nếu $x$ không nguyên).
  * Hằng số & Phép toán: `π` (`pi`), `τ` (`tau`), `φ` (`phi`), `∞` (`inf`), `×` / `·` (`*`), `÷` (`/`), `−` (`-`).
* **Dạng phương trình (`VT = VP`):**
  * Nếu nhập `x^2 = 2x + 3`, chương trình tự chuyển thành khảo sát hàm $F(x) = (x^2) - (2x + 3)$ để tìm nghiệm tại $F(x) = 0$.
  * Nếu nhập `y = x^2 + 1` hoặc `f(x) = x^2 + 1`, chương trình tự hiểu chỉ lấy vế phải.
* **Hàm từng khúc (Piecewise):**
  * Dùng cú pháp điều kiện của Python: `x**2 if x < 0 else (1 if x == 0 else sqrt(x))`
* **Hàm đa trị (Multi-valued):**
  * Dùng `pm(a)` để xuất ra 2 giá trị $+a$ và $-a$ (ví dụ: `pm(sqrt(x))`).
  * Dùng `cac_gia_tri(v1, v2, v3, ...)` để xuất nhiều nhánh tùy ý.

---

## 🌐 Hệ thống Miền giá trị & Xử lý Vô cực ($\pm\infty$)

* **Định dạng đầu vào linh hoạt:** Bạn có thể nhập số nguyên (`-5`), thập phân chuẩn (`0.25`), thập phân kiểu Việt Nam (`0,25`), phân số (`1/3`), ký hiệu khoa học (`1e-3`), hoặc biểu thức hằng số (`pi/2`, `-sqrt(2)`, `2*pi`).
* **Hỗ trợ Vô cực:** Chấp nhận `inf`, `+inf`, `-inf`, `∞`, `-∞`, `oo`, `vc`, `vocuc`.
  * Khi một hoặc hai đầu mút là $\pm\infty$, lưới số học sẽ được sinh trong một **cửa sổ hữu hạn** quanh gốc (mặc định là `[-20, 20]`, chỉnh qua `cauhinh cua_so_vo_cuc <W>`).
  * **Điểm tiệm cận (`tiệm cận`):** Tự động chèn thêm các mốc $\pm 10^2, \pm 10^3, \pm 10^4, \pm 10^6, \pm 10^9, \pm 10^{12}$ nằm ngoài cửa sổ để bạn quan sát sự hội tụ/phân kỳ của hàm số.
  * **Điểm biên vô cực (`biên ∞`):** Chèn dòng kết quả tại chính $-\infty$ và $+\infty$, giá trị được tính bằng **giới hạn** $\lim_{x \to \pm\infty} f(x)$.
* **Chiều duyệt:** Nếu `start > end` (ví dụ `start = 5`, `end = -5`), lưới sẽ duyệt giảm dần. `step` luôn được lấy trị tuyệt đối.

---

## 🏷️ Phân loại Kiểu số & Cột Tồn tại ($\exists / \nexists$)

Mỗi điểm tính toán được phân tích sâu và hiển thị rõ ràng qua các cột trong bảng:

### Cột Tồn tại (`∃`)
* `∃` : Giá trị hữu hạn tồn tại (số thực hoặc số phức).
* `∃∞` : Tồn tại trong tập số thực/phức mở rộng ($+\infty$, $-\infty$, hoặc $\infty$ phức `zoo`).
* `∄` : Không tồn tại (`ERR` do chia cho 0, ngoài miền xác định, tràn số, hoặc `NaN`).

### Cột Kiểu số (`kiểu`) & Đặc điểm (`đặc điểm`)
* **Tập số cơ bản:** `số 0`, `nguyên dương`, `nguyên âm`, `phân số dương`, `phân số âm`, `vô tỉ` (hoặc `vô tỉ?` nếu nhận diện qua số thực dấu phẩy động).
* **Số phức:** `thuần ảo` ($\text{Re}=0, \text{Im}\neq 0$), `phức Gauss` ($a+bi$ với $a,b \in \mathbb{Z}, b\neq 0$), `phức hữu tỉ` ($a,b \in \mathbb{Q}$), `phức`.
* **Dấu `≈` ở đầu nhãn (ví dụ `≈số 0`):** Cho biết kết quả được phân loại dựa trên ngưỡng dung sai (`dung_sai = 1e-12`) do sai số làm tròn của dấu phẩy động (ví dụ $\sin(\pi) \approx 1.22 \times 10^{-16}$ được nhận diện là `≈số 0`).
* **Cột Đặc điểm tự động:** Hiển thị các tính chất số học nổi bật như `ng.tố` (nguyên tố), `hợp số`, `c.phương` (chính phương), `l.phương` (lập phương), `hoàn hảo`, `Fib` (Fibonacci), `t.giác` (số tam giác), `2^k`, `k!`, `chẵn`, `lẻ`, `|z|=1` (trên đường tròn đơn vị), `≈nguyên`, `≈0`.

---

## 🔍 Hệ thống Bộ lọc (Filter) thông minh

Lệnh `loc <biểu thức>` cho phép truy vấn bảng kết quả giống như SQL nhưng bằng cú pháp toán học & tiếng Việt/Anh tự nhiên.

### 1. Các nhóm Nhãn (Tags) có sẵn
Gõ `nhan` trong chương trình để xem toàn bộ hơn 50 nhãn cùng bí danh tiếng Anh/Việt:
* **Tồn tại & Đặc biệt:** `ton_tai` (`exists`), `khong_ton_tai` (`not_exists`), `huu_han` (`finite`), `loi` (`err`), `nan`, `vc` (`inf`), `vc_duong` (`pinf`), `vc_am` (`ninf`), `vc_phuc` (`cinf`).
* **Tập hợp số:** `thuc` (`real`), `phuc` (`complex`), `moi_phuc` (`any_complex`), `ao` (`imag`), `gauss`, `phuc_huu_ti`, `don_vi` (`unit`), `nguyen` (`int`), `tu_nhien` (`nat`), `nguyen_duong` (`nat1`), `nguyen_am` (`negint`), `huu_ti` (`rational`), `phan_so` (`frac`), `vo_ti` (`irrational`), `vo_ti_chac`.
* **Dấu & Khoảng:** `zero`, `duong` (`pos`), `am` (`neg`), `khong_am` (`nonneg`), `khong_duong` (`nonpos`), `doan_01` ($y \in [0, 1]$), `gan_nguyen`, `gan_0`, `rat_lon` ($|y| \ge 10^{15}$), `rat_nho` ($0 < |y| < 10^{-15}$).
* **Số học (cho số nguyên):** `chan` (`even`), `le` (`odd`), `nguyen_to` (`prime`), `hop_so` (`composite`), `chinh_phuong` (`square`), `lap_phuong` (`cube`), `hoan_hao` (`perfect`), `fib` (`fibonacci`), `tam_giac` (`triangular`), `luy_thua_2` (`pow2`), `giai_thua_so`.
* **Khác:** `xap_xi` (`approx`), `chinh_xac` (`exact`), `da_tri` (`branch`), `diem_luoi`, `diem_vc`, `diem_tiem_can`.

### 2. Các Biến động & Hàm trong bộ lọc
* **Biến:** `x` (đầu vào), `y` (giá trị đầu ra), `re` (phần thực), `im` (phần ảo), `mod` (mô-đun $|y|$), `arg` (góc pha), `kieu` (tên kiểu chuỗi), `nhanh` (chỉ số nhánh), `stt` (số thứ tự dòng), `diem` (loại điểm), `loi_msg` (nội dung lỗi).
* **Toán tử:** `and` / `&` / `và`, `or` / `|` / `hoặc`, `not` / `!` / `~` / `không`, so sánh `< <= > >= == !=` (hỗ trợ chuỗi so sánh như `-3 <= x <= 3`).
* **Hàm:** `abs`, `round`, `floor`, `ceil`, `sqrt`, `sin`, `cos`, `tan`, `log`, `exp`, `isclose(a, b)`, `isnan`, `isinf`, `isfinite`, `gcd`.

### 3. Ví dụ câu lệnh lọc
```text
» loc prime and x > 10           # Giá trị y là số nguyên tố và x > 10
» loc complex and re > 0         # Số phức có phần thực dương
» loc imag or gauss              # Số thuần ảo hoặc số nguyên Gauss
» loc -5 <= x <= 5 and not err   # Trong đoạn [-5, 5] và không bị lỗi
» loc isclose(y, 1)              # Giá trị y xấp xỉ bằng 1
» loc frac and abs(y) < 1        # Phân số thực sự nằm trong (-1, 1)
» loc off                        # Tắt bộ lọc, hiển thị lại toàn bộ
```

---

## 📈 Các công cụ Phân tích Giải tích

1. **`min` / `max` / `minmax [y | re | im | abs | arg]`**
   * Tìm giá trị nhỏ nhất và lớn nhất trên tập kết quả (tôn trọng bộ lọc đang bật).
   * So sánh chính xác tuyệt đối bằng `Fraction`. Liệt kê tất cả các điểm $x$ đạt cực trị đó.
   * Nếu miền có chứa $\pm\infty$, tự động cảnh báo nếu hàm không bị chặn hoặc chỉ ra cận trên/dưới ($\sup / \inf$) tại vô cực.
   * Hỗ trợ so sánh theo phần thực (`re`), phần ảo (`im`), mô-đun (`abs`) hoặc góc pha (`arg`) khi hàm trả về số phức.

2. **`cuctri`**
   * **Bước 1 (Rời rạc):** Quét các đoạn liên tục trên lưới để tìm đỉnh/đáy địa phương (kể cả các đoạn bằng phẳng).
   * **Bước 2 (Tinh chỉnh liên tục):** Dùng `scipy.optimize.minimize_scalar` (hoặc thuật toán lát cắt vàng) để tìm tọa độ cực trị chính xác đến $10^{-13}$, sau đó thử nhận diện hằng số đẹp (ví dụ nhận ra `1.5707963267949` chính là `pi/2`).
   * **Bước 3 (Giải tích SymPy):** Tự động tính đạo hàm $f'(x)$, giải phương trình $f'(x) = 0$ trên $\mathbb{R}$ và xét dấu đạo hàm cấp hai $f''(x)$ để kết luận cực đại/cực tiểu chính xác.

3. **`nghiem`**
   * **Nghiệm thực:** Tìm các điểm $f(x)=0$ trực tiếp trên lưới và phát hiện các khoảng đổi dấu $(f(a)\cdot f(b) < 0)$, sau đó dùng phương pháp chia đôi (Bisection) tinh chỉnh nghiệm đến $10^{-15}$ (có cơ chế lọc bỏ nghiệm giả tại các điểm gián đoạn/tiệm cận đứng).
   * **Nghiệm phức:** Nếu có SymPy, giải tìm **toàn bộ nghiệm trong tập số phức $\mathbb{C}$** (dùng `solveset` hoặc `Poly.nroots`). Nếu phương trình siêu việt quá phức tạp, tự động chuyển sang lưới khởi tạo **Newton-Raphson trên mặt phẳng phức** để săn tìm nghiệm phức.

4. **`gioihan <x0>`**
   * Tính giới hạn phải $\lim_{x \to x_0^+} f(x)$, giới hạn trái $\lim_{x \to x_0^-} f(x)$ và kết luận sự tồn tại của giới hạn hai phía.
   * Hỗ trợ $x_0$ là phân số (`1/3`), hằng số (`pi/2`) hoặc vô cực (`inf`, `-inf`).
   * Tự động phát hiện và thông báo nếu $x_0$ là **tiệm cận đứng** hoặc **lỗ thủng khử được** (ví dụ $\frac{x^2-1}{x-1}$ tại $x=1$).

5. **`tiemcan`**
   * Tự động quét toàn bộ điểm lỗi/vô cực trên lưới để xác định **Tiệm cận đứng** ($x = x_0$).
   * Tính giới hạn tại $\pm\infty$ để tìm **Tiệm cận ngang** ($y = y_0$).
   * Nếu $f(x) \to \pm\infty$ tuyến tính, tự động tính $a = \lim \frac{f(x)}{x}$ và $b = \lim (f(x) - ax)$ để tìm phương trình **Tiệm cận xiên** ($y = ax + b$).

---

## 💻 Bảng tổng hợp Lệnh trong chế độ tương tác (REPL)

Bạn có thể gõ nhiều lệnh trên cùng một dòng ngăn cách bởi dấu chấm phẩy `;` (ví dụ: `dat step 0.1 ; cuctri`).

| Lệnh | Bí danh | Cú pháp & Chức năng |
| :--- | :--- | :--- |
| **`nhap`** | `input` | Nhập lại tương tác `start`, `end`, `step`. |
| **`dat`** | `set` | Đặt nhanh một thông số miền: `dat start -inf`, `dat step 0.25`. |
| **`mien`** | | Xem thông tin chi tiết về miền hiện tại và số lượng điểm lưới. |
| **`pt`** | `eq`, `phuongtrinh` | Gõ `pt` để xem danh sách hàm đã đăng ký; `pt <số\|tên>` để chọn; `pt <biểu_thức>` để nhập hàm mới. |
| **`chay`** | `run`, `tinh` | Chạy lại phép tính trên lưới. |
| **`ds`** | `show`, `list`, `xem` | Xem bảng kết quả: `ds` (trang 1), `ds all` (tất cả), `ds 20` (20 dòng đầu), `ds -10` (10 dòng cuối), `ds 15:30` (từ dòng 15 đến 30). |
| **`n` / `p`** | `next` / `prev` | Chuyển sang trang tiếp theo / trang trước đó của bảng kết quả. |
| **`loc`** | `filter` | Lọc kết quả theo biểu thức: `loc prime`, `loc off` (bỏ lọc). |
| **`kieu`** | `types`, `thongke` | Thống kê phân bố kiểu số (biểu đồ thanh ngang), số lượng $\exists / \nexists$ và tần suất các nhãn. |
| **`nhan`** | `tags` | Liệt kê toàn bộ nhãn lọc hợp lệ. Có thể tìm kiếm: `nhan phuc`. |
| **`min` / `max` / `minmax`** | | Tìm giá trị nhỏ nhất / lớn nhất `[y \| re \| im \| abs \| arg]`. |
| **`cuctri`** | `extrema`, `ct` | Khảo sát cực trị địa phương, cực trị liên tục và điểm dừng giải tích. |
| **`nghiem`** | `roots` | Tìm toàn bộ nghiệm thực và nghiệm phức của phương trình. |
| **`gioihan`** | `limit`, `lim` | Tính giới hạn tại $x_0$: `gioihan 0`, `gioihan inf`, `gioihan pi/2`. |
| **`tiemcan`** | `asymptote` | Tìm tất cả tiệm cận đứng, ngang, xiên của hàm số. |
| **`cauhinh`** | `config`, `cfg` | Xem toàn bộ cấu hình (`cauhinh`) hoặc đổi giá trị (`cauhinh backend mp`). |
| **`xuat`** | `export` | Xuất kết quả (đang lọc) ra file: `xuat ketqua.csv`, `xuat data.json`, `xuat out.txt`. |
| **`thuvien`** | `libs` | Kiểm tra phiên bản Python và các thư viện toán học đã cài. |
| **`help`** | `h`, `?`, `hd` | Xem trợ giúp tổng quan hoặc theo chủ đề: `help loc`, `help ham`, `help pt`, `help backend`... |
| **`thoat`** | `exit`, `quit`, `q` | Thoát chương trình. |

---

## ⚙️ Ba Backend tính toán (`py`, `mp`, `sym`)

Đổi backend bằng lệnh `cauhinh backend <tên>` hoặc tham số CLI `--backend`:

1. **`py` (Mặc định — Nhanh & Thông minh):**
   * Kết hợp số nguyên độ dài tùy ý (`int`), phân số chính xác (`Fraction`), số thực dấu phẩy động (`float`) và số phức (`complex`).
   * Khi gặp phép toán quá lớn gây tràn số (`OverflowError`), tự động chuyển sang `mpmath` để tính tiếp mà không báo lỗi.
2. **`mp` (Độ chính xác cao — `mpmath`):**
   * Mọi phép tính đều thực hiện với số chữ số có nghĩa quy định bởi `dps` (mặc định `50` chữ số).
   * Triệt tiêu hoàn toàn sai số làm tròn (ví dụ $\sin(\pi)$ đạt độ chính xác $10^{-50}$).
3. **`sym` (Giải tích ký hiệu — `SymPy`):**
   * Tính toán chính xác dưới dạng biểu thức đại số (ví dụ trả về trực tiếp `sqrt(2)`, `pi/6`, `1/2 + sqrt(3)*I/2`).
   * Biết **chắc chắn 100%** một số là vô tỉ hay hữu tỉ (gắn nhãn `vo_ti_chac`).
   * *Lưu ý:* Tốc độ chậm hơn `py` và `mp`, nên dùng với lưới có số lượng điểm vừa phải.

---

## 🛠️ Cấu hình tùy chỉnh (`CauHinh`)

Bạn có thể sửa trực tiếp trong class `CauHinh` ở đầu file code hoặc đổi nóng trong lúc chạy bằng lệnh `cauhinh <khóa> <giá_trị>`:

| Khóa cấu hình | Mặc định | Ý nghĩa |
| :--- | :--- | :--- |
| `start_mac_dinh` | `"-inf"` | Giá trị `start` mặc định khi bấm Enter. |
| `end_mac_dinh` | `"inf"` | Giá trị `end` mặc định khi bấm Enter. |
| `step_mac_dinh` | `"1"` | Bước nhảy `step` mặc định. |
| `backend` | `"py"` | Bộ máy tính toán: `"py"`, `"mp"`, hoặc `"sym"`. |
| `che_do` | `"tu_dong"` | `"thuc"` (chỉ nhận số thực, lỗi nếu ra phức), `"tu_dong"` (tự sang phức nếu ngoài miền thực như $\sqrt{-1}$), `"phuc"` (luôn tính trên $\mathbb{C}$). |
| `dps` | `50` | Số chữ số thập phân có nghĩa cho backend `mp` và `sym`. |
| `dung_sai` | `1e-12` | Ngưỡng sai số để nhận diện số thực dấu phẩy động là số nguyên, số 0 hoặc phân số. |
| `max_mau` | `10000` | Mẫu số lớn nhất khi xấp xỉ số thập phân về phân số. |
| `log_mac_dinh` | `"e"` | Cơ số mặc định của hàm `log(x)` 1 tham số: `"e"` (ln) hoặc `"10"` (lg). |
| `chia_chinh_xac` | `True` | `True`: phép chia hai số nguyên tạo ra `Fraction` (ví dụ `1/3`). `False`: chia ra `float`. |
| `hang_thap_phan_chinh_xac` | `True` | `True`: hằng số `0.1` trong biểu thức được hiểu chính xác là `Fraction(1, 10)`. |
| `x_dang_phan_so` | `True` | Truyền biến `x` không nguyên vào hàm dưới dạng `Fraction` chính xác. |
| `can_bac_le_thuc` | `True` | Ở chế độ `thuc`, `(-8)**(1/3)` trả về nghiệm thực `-2` thay vì báo lỗi. |
| `cua_so_vo_cuc` | `"20"` | Nửa độ rộng lưới số học thay thế khi đầu mút là $\pm\infty$. |
| `diem_tiem_can` | `True` | Tự động chèn các điểm $\pm 10^k$ khi khảo sát tới $\pm\infty$. |
| `so_diem_toi_da` | `2_000_000` | Giới hạn số điểm lưới tối đa để tránh tràn RAM. |
| `so_chu_so` | `12` | Số chữ số có nghĩa hiển thị trên bảng. |
| `kich_thuoc_trang` | `40` | Số dòng hiển thị trên mỗi trang của lệnh `ds`. |
| `cot_dac_diem` | `True` | Bật/tắt cột `đặc điểm` trong bảng kết quả. |
| `tu_chay` | `True` | Tự động tính lại ngay khi thay đổi miền, phương trình hoặc cấu hình. |

---

## 📚 Thư viện Hàm số & Hằng số tích hợp sẵn

Gõ `help ham` trong chương trình để xem danh sách đầy đủ hơn 100 hàm có sẵn:

* **Lượng giác & Hyperbolic:** `sin`, `cos`, `tan` (`tg`), `cot` (`cotg`), `sec`, `csc`, `asin` (`arcsin`), `acos`, `atan`, `atan2`, `sinh` (`sh`), `cosh` (`ch`), `tanh` (`th`), `asinh`, `acosh`, `atanh`, `sinpi`, `cospi`, `sinc`, `degrees` (`deg`), `radians` (`rad`).
* **Mũ, Căn & Logarit:** `exp`, `expm1`, `exp2`, `exp10`, `ln`, `log(x, b)`, `lg` (`log10`), `log2`, `log1p`, `sqrt` (`can`), `cbrt` (căn bậc 3 thực), `root(x, n)` (căn bậc $n$).
* **Làm tròn & Dấu:** `abs`, `sign` (`sgn`), `floor` (`phan_nguyen`), `ceil`, `trunc`, `frac` (phần lẻ), `lam_tron`, `heaviside` (hàm bước nhảy đơn vị).
* **Số phức:** `re`, `im`, `conj`, `arg` (`phase`), `norm`, `cis(t)` ($e^{it}$), `rect(r, t)`, `polar(z)`.
* **Số học & Tổ hợp:** `factorial` (`fact`), `fact2` ($n!!$), `comb` (`to_hop`), `perm` (`chinh_hop`), `gcd` (`ucln`), `lcm` (`bcnn`), `isqrt`, `fib` (Fibonacci), `lucas`, `isprime`, `nextprime`, `prevprime`, `totient` ($\varphi(n)$ Euler), `so_uoc` ($\tau(n)$), `tong_uoc` ($\sigma(n)$), `mobius` ($\mu(n)$), `tong_chu_so`, `dao_so`, `phan_hoach` ($p(n)$).
* **Hàm Toán học Đặc biệt:** `gamma`, `loggamma`, `digamma`, `psi`, `beta`, `zeta` (Riemann Zeta), `erf`, `erfc`, `erfi`, `erfinv`, `lambertw` (Lambert W), `besselj`, `bessely`, `besseli`, `besselk`, `hankel1`, `hankel2`, `airyai`, `airybi`, `ellipk`, `ellipe`, `legendre`, `chebyt`, `hermite`, `laguerre`, `ei`, `li`, `si`, `ci`, `fresnels`, `fresnelc`, `polylog`, `bernoulli`, `harmonic`, `bell`, `stirling1`, `stirling2`.
* **Giải tích số (dùng `lambda`):**
  * `dao_ham(lambda t: ..., x0, n=1)` : Đạo hàm cấp $n$ tại $x_0$.
  * `tich_phan(lambda t: ..., a, b)` : Tích phân xác định $\int_a^b f(t)\,dt$ (hỗ trợ cận $\pm\infty$).
  * `gioi_han(lambda t: ..., x0, huong=0)` : Giới hạn số tại $x_0$.
  * `sigma(lambda k: ..., a, b)` : Tổng hữu hạn $\sum_{k=a}^b f(k)$.
  * `tich(lambda k: ..., a, b)` : Tích hữu hạn $\prod_{k=a}^b f(k)$.
  * `tong_vo_han(lambda k: ..., a=1)` : Tổng chuỗi vô hạn $\sum_{k=a}^\infty f(k)$.
  * `lap(f, n, x0)` : Lặp hàm $f(f(\dots f(x_0)))$ $n$ lần.
  * `nghiem_so(f, x0)` : Tìm nghiệm gần $x_0$.
* **Hằng số:** `pi` ($\pi$), `e`, `tau` ($2\pi$), `phi` (tỉ lệ vàng $\frac{1+\sqrt{5}}{2}$), `i` / `j` (đơn vị ảo), `inf`, `nan`, `euler_gamma` ($\gamma$), `catalan`, `glaisher`, `khinchin`, `apery` ($\zeta(3)$).

---

## 🎯 Ví dụ thực chiến

### Ví dụ 1: Săn số nguyên tố từ đa thức Euler $f(x) = x^2 + x + 41$
```text
» pt x^2 + x + 41
» dat start 0 ; dat end 50 ; dat step 1
» loc prime
» kieu
```
*Kết quả:* Lọc ra toàn bộ các dòng mà $f(x)$ cho ra số nguyên tố, kèm thống kê tỷ lệ phần trăm số nguyên tố xuất hiện.

### Ví dụ 2: Khảo sát hàm phân thức có tiệm cận xiên và lỗ thủng
```text
» pt (x^2 + 1)/(x - 2)
» dat start -inf ; dat end inf ; dat step 1
» tiemcan
» gioihan 2
```
*Kết quả:* Chỉ ra tiệm cận đứng $x = 2$ (trái $\to -\infty$, phải $\to +\infty$) và tiệm cận xiên $y = x + 2$ khi $x \to \pm\infty$.

### Ví dụ 3: Giải phương trình bậc 5 tìm cả nghiệm thực lẫn nghiệm phức
```text
» pt x^5 - x + 1 = 0
» nghiem
```
*Kết quả:* Tìm được 1 nghiệm thực $x \approx -1.16730397826142$ và đầy đủ 4 nghiệm phức liên hợp còn lại.

### Ví dụ 4: Khảo sát hàm đa trị $\pm\sqrt{x}$ trên toàn trục số
```text
» pt pm(sqrt(x))
» dat start -4 ; dat end 4 ; dat step 1
» ds all
```
*Kết quả:* Mỗi giá trị $x$ sinh ra 2 dòng (`nhánh 0` và `nhánh 1`); với $x < 0$ tự động chuyển sang cặp số thuần ảo $\pm i\sqrt{|x|}$.