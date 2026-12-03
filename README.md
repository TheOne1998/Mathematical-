# 🧮 Khảo Sát Hàm Số, Phương Trình & Bất Phương Trình Trên Lưới Giá Trị (`ham_khao_sat.py`)

**Phiên bản:** `3.0`

Một công cụ dòng lệnh (CLI & REPL tương tác) mạnh mẽ viết bằng Python để **tính toán, phân loại kiểu số, lọc dữ liệu và phân tích giải tích** (bảng biến thiên, cực trị, nghiệm thực/phức, tập nghiệm bất phương trình, giới hạn, tiệm cận) cho bất kỳ hàm số, phương trình hoặc bất phương trình nào trên một lưới giá trị tùy chỉnh — hỗ trợ đầy đủ từ số nguyên chính xác tuyệt đối, phân số, số thực, số phức cho đến vô cực ($\pm\infty$), cùng giao diện terminal tự động thích ứng kích thước cửa sổ.

---

## 📑 Mục Lục

1. ✨ Tính năng nổi bật
2. 📦 Cài đặt & Thư viện
3. 🚀 Cách sử dụng nhanh (CLI & REPL)
4. ✍️ Thêm & Đăng ký phương trình của riêng bạn
5. 📐 Cú pháp viết toán học tự nhiên
6. 🌐 Hệ thống Miền giá trị & Xử lý Vô cực ($\pm\infty$)
7. 🏷️ Phân loại Kiểu số, Cột Tồn tại ($\exists / \nexists$) & Cột Thỏa ($\checkmark / \times$)
8. 🔍 Hệ thống Bộ lọc (Filter) thông minh
9. 📈 Các công cụ Phân tích Giải tích & Bảng biến thiên
10. 💻 Bảng tổng hợp Lệnh trong chế độ tương tác (REPL)
11. ⚙️ Ba Backend tính toán (`py`, `mp`, `sym`)
12. 🛠️ Cấu hình tùy chỉnh (`CauHinh`)
13. 📚 Thư viện Hàm số & Hằng số tích hợp sẵn
14. 🎯 Ví dụ thực chiến

---

## ✨ Tính năng nổi bật

* **Chính xác tuyệt đối không sai số tích lũy:** Lưới điểm chạy bằng `Fraction` (phân số). Bước nhảy `0.1` đi từ `0` đến `1` sẽ cho đúng `0.1, 0.2, 0.3` chứ không bao giờ bị lỗi `0.30000000000000004`. Phép chia nguyên như `1/3` được giữ nguyên dạng phân số; hằng số thập phân trong công thức (`0.1`) mặc định được hiểu chính xác là `1/10`.
* **Hỗ trợ miền vô cực (`-inf` đến `+inf`):** Tự động tạo cửa sổ lưới quanh gốc tọa độ, chèn thêm các mốc tiệm cận ($\pm 10^k$) và tự động tính **giới hạn tại $\pm\infty$** bằng giải tích (SymPy) hoặc số học độ chính xác cao (mpmath).
* **Viết toán học tự nhiên:** Hỗ trợ nhân ngầm (`2x`, `2(x+1)`), lũy thừa `^`, ký hiệu Unicode (`√x`, `∛x`, `|x|`, `π`, `τ`, `φ`, `∞`, `²`–`⁷`, `⁻¹`, `n!`), phương trình hai vế (`x^2 = 2x + 3`), bất phương trình (`<`, `<=`, `>`, `>=`, `!=`, chuỗi `1 < x^2 <= 9`, hệ `and`/`or`/`not` hoặc `và`/`hoặc`), hàm từng khúc (`if...else`), và hàm đa trị (`pm(sqrt(x))` trả về cả 2 nhánh $\pm\sqrt{x}$).
* **Nhận diện & Phân loại Kiểu số sâu sắc (hơn 100 nhãn):** Tự động gắn nhãn cho mỗi kết quả: số nguyên dương/âm/0, phân số (đơn vị, thập phân hữu hạn/tuần hoàn, nhị phân, thực sự/không thực sự), vô tỉ (vô tỉ bậc 2, bội của $\pi$, đại số, siêu việt), thuần ảo, số nguyên Gauss ($a+bi$), số nguyên Eisenstein, nguyên tố Gauss, căn của 1, góc phần tư I–IV, số nguyên tố (sinh đôi, Sophie Germain, an toàn, Mersenne, Fermat, đối xứng), bán nguyên tố, hợp số, chính phương, lập phương, số hoàn hảo, dư/thiếu, Fibonacci, Lucas, Catalan, tam giác, đối xứng, Harshad, Armstrong, hạnh phúc, lũy thừa của 2, điểm trên đường tròn đơn vị ($|z|=1$), v.v.
* **Bộ lọc biểu thức Logic siêu mạnh:** Lọc kết quả ngay lập tức bằng ngôn ngữ tự nhiên kết hợp toán học, ví dụ: `loc prime and x > 10`, `loc complex and goc2`, `loc thoa and not err`.
* **Phân tích giải tích & đại số tự động:** Lập **bảng biến thiên (`bbt`)**, giải **tập nghiệm bất phương trình (`bpt`)**, tìm Min/Max toàn cục, cực trị địa phương (kết hợp tối ưu hóa liên tục & giải đạo hàm $f'(x)=0$), giải toàn bộ nghiệm thực & nghiệm phức, tính giới hạn trái/phải, phát hiện "lỗ thủng" khử được, tìm đủ 3 loại tiệm cận (đứng, ngang, xiên), và soi chi tiết từng dòng (`chitiet <stt>`).
* **Màn hình thích ứng thông minh:** Luồng nền theo dõi kích thước terminal (`SIGWINCH` + thăm dò mỗi `0.25s`), tự co giãn cột, ẩn cột ưu tiên thấp khi hẹp, bọc ô dài, chuyển sang dạng thẻ khi cửa sổ quá nhỏ, và chia khối cho bảng biến thiên.
* **Xuất dữ liệu đa định dạng:** Xuất kết quả (hoặc tập kết quả đang lọc) ra `.xlsx`, `.csv`, `.tsv`, `.json`, `.html`, `.md`, `.pkl`, hoặc `.txt`.

---

## 📦 Cài đặt & Thư viện

Chương trình chỉ cần **Python 3.8+** là chạy được ngay (không bắt buộc cài thêm gì). Tuy nhiên, để mở khóa toàn bộ sức mạnh giải tích, bảng biểu, xuất Excel/Markdown và các hàm đặc biệt, bạn nên cài đặt các thư viện sau:

```bash
pip install numpy scipy pandas mpmath sympy openpyxl tabulate
```

| Thư viện | Vai trò trong chương trình | Nếu thiếu thư viện này? |
| :--- | :--- | :--- |
| **`mpmath`** | Backend `mp` (độ chính xác tùy ý `dps`), hàm đặc biệt (Gamma, Bessel, Zeta, Lambert W...), giải tích số (`dao_ham`, `tich_phan`, `gioi_han`, `tong_vo_han`, `nghiem_so`), ước lượng giới hạn $\pm\infty$, nhận dạng vô tỉ bậc 2 và hằng số ($\pi, e, \sqrt{2}$). | Mất backend `mp`, giảm độ chính xác giới hạn số và thiếu nhiều hàm đặc biệt. |
| **`sympy`** | Backend `sym` (tính toán ký hiệu chính xác tuyệt đối), chứng minh số vô tỉ/đại số/siêu việt, giải chính xác $f'(x)=0$ cho `cuctri` & `bbt`, tìm toàn bộ nghiệm phức, giải tập nghiệm bất phương trình trên $\mathbb{R}$, tính giới hạn giải tích. | Mất backend `sym`, chỉ giải nghiệm/cực trị/bpt bằng phương pháp số trên lưới. |
| **`pandas`** | In bảng kết quả `ds` và thống kê `kieu` qua `DataFrame`, hỗ trợ xuất `.xlsx`, `.html`, `.md`, `.csv`, `.tsv`, `.json`, `.pkl`. | Tự động chuyển sang in bảng thuần và chỉ xuất `.csv`, `.json`, `.txt`. |
| **`scipy`** | Tối ưu hóa liên tục chính xác cao (`minimize_scalar`) khi tìm cực trị, tính tích phân dự phòng, namespace `sp` (`scipy.special`). | Tự động chuyển sang thuật toán tìm kiếm lát cắt vàng (Golden-section search) thuần Python. |
| **`numpy`** | Cung cấp namespace `np` / `numpy` trong biểu thức và chuẩn hóa kiểu số `np.generic`. | Không ảnh hưởng đến các tính năng lõi. |

> **Lưu ý:** Thiếu bất kỳ thư viện nào chương trình cũng **tự động giảm cấp tính năng một cách mượt mà** chứ không bao giờ báo lỗi dừng đột ngột. Gõ lệnh `thuvien` trong chương trình để kiểm tra trạng thái cài đặt.

---

## 🚀 Cách sử dụng nhanh (CLI & REPL)

### 1. Chế độ tương tác (REPL) — Khuyên dùng

Chạy trực tiếp file Python:

```bash
python3 ham_khao_sat.py
```

Chương trình sẽ hiển thị banner, hỏi `start`, `end`, `step` (bấm `Enter` để giữ giá trị mặc định trong `[ngoặc]`), tính toán phương trình hiện tại, in bảng kết quả và mở dấu nhắc lệnh `»` để bạn thao tác phân tích, lọc, đổi hàm... Gõ `batdau` để xem hướng dẫn nhanh 5 bước hoặc `help` bất cứ lúc nào để xem toàn bộ lệnh.

### 2. Chế độ dòng lệnh một lần (CLI Flags)

Phù hợp để chạy nhanh, viết script tự động hoặc xuất dữ liệu:

```bash
# Khảo sát hàm bậc 2 trên đoạn [-5, 5] với bước 0.5
python3 ham_khao_sat.py --pt "x**2 - 4" --start -5 --end 5 --step 0.5

# Khảo sát căn bậc 2 từ -∞ đến +∞, chỉ lọc các giá trị phức và chạy chuỗi lệnh phân tích
python3 ham_khao_sat.py --pt "sqrt(x)" --start -inf --end inf --step 1 \
                        --loc "phuc" --lenh "ds all" "kieu" "cuctri"

# Dùng backend SymPy chính xác tuyệt đối với 50 chữ số thập phân
python3 ham_khao_sat.py --pt "sin(x)" --start 0 --end "pi" --step "pi/6" \
                        --backend sym --dps 50 --lenh "ds all"

# Giải bất phương trình và lập bảng biến thiên trên terminal rộng 100 cột
python3 ham_khao_sat.py --pt "x^2 - 4x + 3 > 0" --khong-nhap --rong 100 \
                        --lenh "ds" "bpt"
```

**Danh sách tham số CLI:**
* `--start <val>`, `--end <val>`, `--step <val>`: Thiết lập miền khảo sát (hỗ trợ giá trị bắt đầu bằng dấu `-` như `--start -inf`).
* `--pt <tên | số_thứ_tự | biểu_thức>`: Chọn phương trình có sẵn hoặc truyền thẳng biểu thức/bất phương trình.
* `--backend <py | mp | sym>`: Chọn bộ máy tính toán.
* `--che-do <thuc | tu_dong | phuc>`: Chọn chế độ miền giá trị.
* `--dps <số_nguyên>`: Số chữ số thập phân có nghĩa (cho backend `mp` và `sym`).
* `--loc <biểu_thức_lọc>`: Áp dụng bộ lọc ngay khi chạy.
* `--lenh <lệnh_1> <lệnh_2> ...`: Thực thi tuần tự các lệnh REPL rồi thoát.
* `--khong-nhap`: Bỏ qua bước hỏi `start/end/step`, dùng ngay giá trị mặc định trong cấu hình hoặc tham số CLI.
* `--khong-mau`: Tắt tô màu ANSI trên terminal.
* `--rong <int>`, `--hang <int>`: Ép cứng số cột / số hàng của màn hình hiển thị (mặc định tự đo theo terminal).

**Biến môi trường hỗ trợ:**
* `NO_COLOR`: Đặt giá trị bất kỳ để tắt tô màu ANSI.
* `KHAO_SAT_DEBUG`: Đặt giá trị bất kỳ để in chi tiết traceback khi gặp lỗi không mong muốn.

---

## ✍️ Thêm & Đăng ký phương trình của riêng bạn

Bạn có **2 cách** để đưa hàm số, phương trình hoặc bất phương trình vào chương trình:

### Cách 1: Nhập trực tiếp lúc đang chạy (Nhanh)

Tại dấu nhắc `»`, gõ lệnh `pt` kèm biểu thức:

```text
» pt x^3 - 3x + 1
» pt sin(x) = x/2
» pt 1 < x^2 <= 9
```

*(Nếu muốn ép hiểu như một biểu thức mới thay vì tên đã đăng ký, dùng `pt moi <biểu_thức>`.)*

### Cách 2: Lưu cố định trong mã nguồn (Cho các hàm phức tạp)

Mở file Python, kéo xuống phần **`KHU VỰC NHẬP PHƯƠNG TRÌNH (SỬA Ở ĐÂY)`** (được đánh dấu khung `████` rất rõ):

1. **Đăng ký dạng biểu thức chuỗi:**
   ```python
   dang_ky_bieu_thuc("ten_ham", "2x^2 - 3x + 1", "Mô tả ngắn gọn về hàm")
   ```
2. **Đăng ký bằng hàm Python thuần túy (dùng decorator `@dang_ky`):**
   Cho phép dùng câu lệnh điều kiện, vòng lặp, biến cục bộ, thư viện ngoài, hoặc trả về một `list`/`tuple` nếu là hàm đa trị:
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
   ```python
   PHUONG_TRINH_HIEN_TAI = "ten_ham"
   ```

**Các nhóm mẫu có sẵn trong `REGISTRY`:**
* **Đa thức / Hữu tỷ / Phương trình:** `tuyen_tinh`, `bac2`, `bac3`, `bac4`, `huu_ti`, `nghich_dao`, `huu_ti2`, `phuong_trinh`, `pt_phuc`, `pt_phuc2`, `bac5`.
* **Căn, mũ, logarit:** `can2`, `can3`, `can_nx`, `ln`, `lg`, `log_co_so`, `mu2`, `exp_gauss`, `can_phuc`, `log_abs`, `x_mu_x`.
* **Lượng giác:** `sin`, `tan`, `sinc`, `sin_xx`, `asin`, `acosh`.
* **Phức:** `exp_i`, `phuc_hon_hop`, `euler`, `can_i`.
* **Đặc biệt / Số học / Giải tích:** `gamma`, `giai_thua`, `zeta`, `fibonacci`, `bessel`, `lambert`, `erf`, `phan_nguyen`, `euler_phi`, `la_nguyen_to`, `tuyet_doi`, `tung_khuc`, `hai_nhanh`, `tong_chuoi`, `tich_phan`, `dao_ham`, `gioi_han`, `tuan_hoan`, `python_tuy_y`.
* **Bất phương trình:** `bpt_bac2`, `bpt_chuoi`, `bpt_tuyet_doi`, `bpt_phan_thuc`, `bpt_can`, `bpt_he`, `bpt_hoac`, `bpt_log`, `bpt_mu`, `bpt_luong_giac`, `bpt_khac`.

---

## 📐 Cú pháp viết toán học tự nhiên

Trình biên dịch AST tích hợp sẵn giúp bạn viết biểu thức gần giống hệt như viết trên giấy, đồng thời đảm bảo an toàn (sandboxed):

* **Biến số:** Mặc định là `x` (cũng tự động nhận diện `t`, `z`, `n` nếu biểu thức chỉ chứa duy nhất 1 biến chưa định nghĩa).
* **Nhân ngầm (Implicit Multiplication):**
  * `2x` $\rightarrow$ `2*x`
  * `2(x + 1)` $\rightarrow$ `2*(x + 1)`
  * `(x + 1)(x - 1)` $\rightarrow$ `(x + 1)*(x - 1)`
  * `2pi` $\rightarrow$ `2*pi`
  *(Lưu ý: Hàm số vẫn cần ngoặc đơn, ví dụ viết `sin(x)` chứ không viết `sin x`.)*
* **Ký hiệu toán học Unicode & Viết tắt:**
  * Lũy thừa: `x^2`, `x**2`, `x²`, `x³`, `x⁴`, `x⁵`, `x⁶`, `x⁷`, `x⁻¹`.
  * Căn thức: `√x` (`sqrt(x)`), `∛x` (`cbrt(x)`), `root(x, n)` / `nthroot(x, n)` (căn bậc $n$).
  * Trị tuyệt đối: `|x - 2|` $\rightarrow$ `abs(x - 2)` *(lưu ý: không lồng dấu `|...|` bên trong nhau, hãy dùng `abs()` nếu lồng)*.
  * Giai thừa: `x!`, `(x + 1)!` $\rightarrow$ `factorial(...)` (tự động mở rộng sang hàm Gamma $\Gamma(x+1)$ nếu $x$ không nguyên).
  * Hằng số & Phép toán: `π` (`pi`), `τ` (`tau`), `φ` (`phi`), `∞` (`inf`), `ⅈ` (`i`), `×` / `·` / `⋅` (`*`), `÷` (`/`), `−` / `–` / `—` (`-`), `≤` (`<=`), `≥` (`>=`), `≠` (`!=`).
* **Dạng phương trình (`VT = VP`):**
  * Nếu nhập `x^2 = 2x + 3`, chương trình tự chuyển thành khảo sát hàm $F(x) = (x^2) - (2x + 3)$, đánh dấu `✓` tại $F(x) = 0$ và tìm nghiệm bằng lệnh `nghiem`.
  * Nếu nhập `y = x^2 + 1`, `f(x) = x^2 + 1`, hoặc `F(x) = ...`, chương trình tự hiểu chỉ lấy vế còn lại.
* **Dạng bất phương trình (`bpt`):**
  * So sánh đơn: `x^2 - 4x + 3 > 0`, `|x - 1| < 2`, `x^2 != 4`.
  * Chuỗi so sánh: `1 < x^2 <= 9`.
  * Hệ & Tổ hợp logic: dùng `and` (`&&`, `;`, `và`), `or` (`hoặc`), `not`. Ví dụ: `x^2 - 1 >= 0 and x < 3` hoặc `x < -2 or x^2 > 9`.
* **Hàm từng khúc (Piecewise):**
  * Dùng cú pháp điều kiện của Python: `x**2 if x < 0 else (1 if x == 0 else sqrt(x))`
* **Hàm đa trị (Multi-valued):**
  * Dùng `pm(a)` để xuất ra 2 giá trị $+a$ và $-a$ (ví dụ: `pm(sqrt(x))`).
  * Dùng `cac_gia_tri(v1, v2, v3, ...)` để xuất nhiều nhánh tùy ý.

---

## 🌐 Hệ thống Miền giá trị & Xử lý Vô cực ($\pm\infty$)

* **Định dạng đầu vào linh hoạt:** Bạn có thể nhập số nguyên (`-5`), thập phân chuẩn (`0.25`), thập phân kiểu Việt Nam (`0,25`), phân số (`1/3`), ký hiệu khoa học (`1e-3`), hoặc biểu thức hằng số (`pi/2`, `-sqrt(2)`, `2*pi`).
* **Hỗ trợ Vô cực:** Chấp nhận `inf`, `+inf`, `-inf`, `∞`, `-∞`, `oo`, `+oo`, `-oo`, `vc`, `+vc`, `-vc`, `vocuc`, `vôcực`.
  * Khi một hoặc hai đầu mút là $\pm\infty$, lưới số học sẽ được sinh trong một **cửa sổ hữu hạn** quanh gốc (mặc định là `[-20, 20]` khi cả hai đầu vô cực, `[a, a+20]` khi `end=+∞`, `[b-20, b]` khi `start=-∞`; chỉnh qua `cauhinh cua_so_vo_cuc <W>`).
  * **Điểm tiệm cận (`tiệm cận`):** Tự động chèn thêm các mốc $\pm 10^2, \pm 10^3, \pm 10^4, \pm 10^6, \pm 10^9, \pm 10^{12}$ (`muc_tiem_can`) nằm ngoài cửa sổ để quan sát sự hội tụ/phân kỳ.
  * **Điểm biên vô cực (`biên ∞`):** Chèn dòng kết quả tại chính $-\infty$ và $+\infty$, giá trị được tính bằng **giới hạn** $\lim_{x \to \pm\infty} f(x)$. Với bất phương trình, trạng thái `thỏa` tại `±∞` được suy ra từ tính ổn định ở các điểm rất xa `±10^k` (hoặc báo dao động nếu lúc đúng lúc sai).
* **Chiều duyệt & Giới hạn:** Nếu `start > end` (ví dụ `start = 5`, `end = -5`), lưới sẽ duyệt giảm dần. `step` luôn được lấy trị tuyệt đối. Số điểm lưới tối đa mặc định là `2_000_000` (`so_diem_toi_da`).

---

## 🏷️ Phân loại Kiểu số, Cột Tồn tại ($\exists / \nexists$) & Cột Thỏa ($\checkmark / \times$)

Mỗi điểm tính toán được phân tích sâu và hiển thị rõ ràng qua các cột trong bảng (bảng tự co giãn, ẩn cột ưu tiên thấp hoặc chuyển dạng thẻ nếu terminal hẹp):

| Cột | Ý nghĩa |
| :--- | :--- |
| **`#`** | Số thứ tự dòng (dùng để soi chi tiết bằng lệnh `chitiet <#>`). |
| **`x`** | Giá trị `x` đưa vào hàm (in gọn dạng nguyên, phân số, hoặc thập phân nếu mẫu chỉ chứa thừa số 2 và 5). |
| **`y = f(x)`** | Giá trị tính được (`a + bi` nếu phức; `VT - VP` với phương trình/bất phương trình đơn; `1`/`0` hoặc `đúng`/`sai` với hệ nhiều điều kiện; `ERR: lý do` nếu lỗi). |
| **`kiểu`** | Loại số chính: `số 0`, `nguyên dương`, `nguyên âm`, `phân số dương`, `phân số âm`, `vô tỉ`, `vô tỉ?`, `thuần ảo`, `phức Gauss`, `phức hữu tỉ`, `phức`, `logic (đúng/sai)`, `+∞`, `-∞`, `∞ phức`, `NaN`, `ERR`. |
| **`∃`** | `∃` (tồn tại hữu hạn), `∃∞` (vô cực), `∄` (không tồn tại — `ERR` hoặc `NaN`). |
| **`thỏa`** | Chỉ hiện với phương trình / bất phương trình: `✓` (thỏa), `✗` (không thỏa), `–` (không xác định / `ERR`). |
| **`điểm`** | Trống với điểm lưới thường; hiện `biên ∞`, `tiệm cận`, hoặc `nhánh<k>` với hàm đa trị. |
| **`đặc điểm`** | Tóm tắt tối đa 4 tính chất nổi bật (như `ng.tố`, `sinh đôi`, `bán ng.tố`, `c.phương`, `Fib`, `TP tuần hoàn`, `Gauss-tố`, `|z|=1`...). |

* **Dấu `≈` ở đầu nhãn (ví dụ `≈số 0`):** Cho biết kết quả được phân loại dựa trên ngưỡng dung sai (`dung_sai = 1e-12`) do sai số làm tròn dấu phẩy động (ví dụ $\sin(\pi) \approx 1.22 \times 10^{-16}$ được nhận diện là `≈số 0`).
* **Màu sắc ANSI trên terminal:** Xanh lá = số nguyên, xanh dương nhạt = phân số, tím = số phức, vàng = $\pm\infty$, đỏ = lỗi (`ERR`/`NaN`).

---

## 🔍 Hệ thống Bộ lọc (Filter) thông minh

Lệnh `loc <biểu thức>` cho phép truy vấn bảng kết quả giống như SQL nhưng bằng cú pháp toán học & tiếng Việt/Anh tự nhiên.

### 1. Tất cả 13 nhóm Nhãn (100+ nhãn)

Gõ `nhan` (hoặc `nhan <từ_khóa>`) trong chương trình để xem bảng đầy đủ kèm bí danh. Các nhãn đánh dấu `⏱` là **nhãn nặng** (cần phân tích thừa số nguyên tố hoặc tìm đa thức tối tiểu) nên chỉ tính khi bạn lọc trực tiếp theo chúng, dùng `chitiet`, hoặc khi bảng có $\le 20.000$ dòng:

1. **Tồn tại / Lỗi:** `ton_tai` (`exists`, `ex`), `ton_tai_vc` (`exists_inf`), `khong_ton_tai` (`not_exists`, `nexists`), `huu_han` (`finite`), `loi` (`err`, `error`), `nan`, `vc` (`inf`, `oo`), `vc_duong` (`pinf`), `vc_am` (`ninf`), `vc_phuc` (`cinf`, `zoo`).
2. **Thỏa / Không thỏa:** `thoa` (`sat`, `true`, `dung`, `nghiem_dung`), `khong_thoa` (`unsat`, `false`, `sai`).
3. **Tập số ($\mathbb{N} \subset \mathbb{Z} \subset \mathbb{Q} \subset \mathbb{R} \subset \mathbb{C}$):** `nguyen` (`int`, `Z`), `tu_nhien` (`nat`, `N`), `nguyen_duong` (`nat1`, `posint`), `nguyen_am` (`negint`), `huu_ti` (`rational`, `Q`), `phan_so` (`frac`, `fraction`), `vo_ti` (`irrational`, `I`), `vo_ti_chac` (`irrational_proven`), `thuc` (`real`, `R`), `phuc` (`complex`, `C`, phần ảo $\neq 0$), `moi_phuc` (`any_complex`, mọi số hữu hạn trong $\mathbb{C}$).
4. **Dấu / Cỡ:** `zero`, `duong` (`pos`), `am` (`neg`), `khong_am` (`nonneg`), `khong_duong` (`nonpos`), `doan_01` ($y \in [0, 1]$), `nho_hon_1` (`lt1`), `lon_hon_1` (`gt1`), `gan_nguyen` (`near_int`), `gan_0` (`near_zero`), `rat_lon` ($|y| \ge 10^{15}$), `rat_nho` ($0 < |y| < 10^{-15}$).
5. **Số nguyên (cơ bản):** `chan` (`even`), `le` (`odd`), `nguyen_to` (`prime`), `hop_so` (`composite`), `chinh_phuong` (`square`), `lap_phuong` (`cube`), `hoan_hao` (`perfect`), `fib` (`fibonacci`), `tam_giac` (`triangular`), `luy_thua_2` (`pow2`), `giai_thua_so` (`factorial_number`).
6. **Số nguyên (nâng cao):** `doi_xung` (`palindrome`), `harshad` (`niven`), `armstrong` (`narcissistic`), `hanh_phuc` (`happy`), `lap_so` (`repdigit`), `pronic` (`oblong`), `lucas_so` (`lucas`), `fermat_so` (`fermat`), `dang_mersenne` (`mersenne_form`), `catalan_so` (`catalan`), `luy_thua_hoan_hao` (`perfect_power`) ⏱, `khong_chua_binh_phuong` (`squarefree`) ⏱, `ban_nguyen_to` (`semiprime`) ⏱, `luy_thua_nguyen_to` (`prime_power`) ⏱, `thua` (`abundant`) ⏱, `thieu` (`deficient`) ⏱, `tong_hai_binh_phuong` (`sum_two_squares`) ⏱.
7. **Các loại số nguyên tố:** `nguyen_to_sinh_doi` (`twin_prime`) ⏱, `nguyen_to_sophie` (`sophie_germain`) ⏱, `nguyen_to_an_toan` (`safe_prime`) ⏱, `nguyen_to_mersenne` (`mersenne_prime`) ⏱, `nguyen_to_fermat` (`fermat_prime`) ⏱, `nguyen_to_doi_xung` (`palindromic_prime`) ⏱.
8. **Hữu tỉ:** `phan_so_don_vi` (`unit_fraction`), `thap_phan_huu_han` (`terminating`), `thap_phan_tuan_hoan` (`repeating`), `luong_nhi_phan` (`dyadic`), `phan_so_that_su` (`proper`), `phan_so_khong_that_su` (`improper`).
9. **Vô tỉ / Đại số:** `vo_ti_bac2` (`quadratic_irrational`, `surd`) ⏱, `boi_huu_ti_pi` (`pi_multiple`) ⏱, `dai_so` (`algebraic`) ⏱, `sieu_viet` (`transcendental`) ⏱.
10. **Số phức:** `ao` (`imag`), `gauss` (`gaussian`), `phuc_huu_ti` (`complex_rational`), `don_vi` (`unit`, $|z|=1$), `goc1` (`q1`) .. `goc4` (`q4`), `re_nguyen` (`re_int`), `im_nguyen` (`im_int`), `re_huu_ti`, `im_huu_ti`, `modul_nguyen` (`int_modulus`) ⏱, `can_don_vi` (`root_of_unity`) ⏱, `eisenstein` (`eisenstein_int`) ⏱, `gauss_nguyen_to` (`gaussian_prime`) ⏱.
11. **Độ chính xác & Nhánh:** `xap_xi` (`approx`), `chinh_xac` (`exact`), `da_tri` (`branch`).
12. **Kiểu Python gốc:** `py_int`, `py_float`, `py_complex`, `py_fraction`, `py_mpf` (`py_mpc`), `py_sympy`, `py_decimal`.
13. **Loại điểm trên lưới:** `diem_luoi` (`grid`), `diem_vc` (`at_inf`), `diem_tiem_can` (`asymptotic`).

### 2. Các Biến động & Hàm trong bộ lọc

* **Biến:** `x` (đầu vào), `y` (giá trị đầu ra), `re` (phần thực), `im` (phần ảo), `mod` (mô-đun $|y|$), `arg` (góc pha), `kieu` (tên kiểu chuỗi), `nhanh` (chỉ số nhánh), `stt` (số thứ tự dòng), `diem` (loại điểm), `loi_msg` (nội dung lỗi), `bd` (chuỗi hiển thị của `y`).
* **Toán tử:** `and` / `&` / `&&` / `và`, `or` / `|` / `||` / `hoặc`, `not` / `!` / `~` / `không`, so sánh `< <= > >= == !=` (hỗ trợ chuỗi so sánh như `-3 <= x <= 3`).
* **Hàm:** `abs`, `round`, `min`, `max`, `int`, `float`, `floor`, `ceil`, `sqrt`, `sin`, `cos`, `tan`, `log`, `exp`, `len`, `isclose(a, b)`, `isnan`, `isinf`, `isfinite`, `gcd`.

### 3. Ví dụ câu lệnh lọc

```text
» loc prime and x > 10           # Giá trị y là số nguyên tố và x > 10
» loc twin_prime                 # Lọc các số nguyên tố sinh đôi
» loc complex and goc2           # Số phức nằm ở góc phần tư II
» loc imag or gauss              # Số thuần ảo hoặc số nguyên Gauss
» loc -5 <= x <= 5 and not err   # Trong đoạn [-5, 5] và không bị lỗi
» loc thoa                       # Chỉ các điểm x thỏa bất phương trình
» loc isclose(y, 1)              # Giá trị y xấp xỉ bằng 1
» loc repeating and proper       # Phân số thực sự có thập phân vô hạn tuần hoàn
» loc off                        # Tắt bộ lọc, hiển thị lại toàn bộ
```

---

## 📈 Các công cụ Phân tích Giải tích & Bảng biến thiên

1. **`bbt` (Bảng biến thiên)**
   * Tự động quét miền `[start, end]` (kể cả $\pm\infty$), tìm biên miền xác định, cực điểm, lỗ thủng và kết hợp giải $f'(x) = 0$ bằng `sympy` + tối ưu hóa số để dựng bảng biến thiên gồm 3 hàng: `x`, `f'(x)` (`+`, `-`, `0`, `‖`), và `f(x)` (`↗` đồng biến, `↘` nghịch biến, `////` ngoài miền xác định, `○` lỗ thủng, `‖` tiệm cận đứng/nhảy).
   * Tự động chia nhiều khối khi bảng rộng hơn chiều ngang cửa sổ terminal.
   * Tóm tắt rõ khoảng đồng biến, khoảng nghịch biến, cực đại, cực tiểu và các điểm gián đoạn.

2. **`bpt` (Giải tập nghiệm Bất phương trình)**
   * Thống kê số điểm lưới thỏa (`✓`), không thỏa (`✗`), lỗi (`–`).
   * Dùng `sympy` (`solve_univariate_inequality`) để xuất **tập nghiệm chính xác** trên $\mathbb{R}$ theo ký hiệu khoảng Việt Nam, ví dụ: `(-∞; 1) ∪ (3; +∞)` hoặc `[-3; -1) ∪ (1; 3]`.
   * Đồng thời dùng phương pháp chia đôi tinh chỉnh các điểm biên trực tiếp từ lưới (hữu ích khi hàm chứa thành phần siêu việt mà SymPy không giải được dạng đóng).

3. **`min` / `max` / `minmax [y | re | im | abs | arg]`**
   * Tìm giá trị nhỏ nhất và lớn nhất trên tập kết quả (tôn trọng bộ lọc đang bật).
   * So sánh chính xác tuyệt đối bằng `Fraction`. Liệt kê tất cả các điểm $x$ đạt cực trị đó.
   * Nếu miền có chứa $\pm\infty$, tự động cảnh báo nếu hàm không bị chặn hoặc chỉ ra cận trên/dưới ($\sup / \inf$) tại vô cực.
   * Hỗ trợ so sánh theo phần thực (`re`), phần ảo (`im`), mô-đun (`abs`) hoặc góc pha (`arg`) khi hàm trả về số phức.

4. **`cuctri`**
   * **Bước 1 (Rời rạc):** Quét các đoạn liên tục trên lưới để tìm đỉnh/đáy địa phương (kể cả các đoạn bằng phẳng).
   * **Bước 2 (Tinh chỉnh liên tục):** Dùng `scipy.optimize.minimize_scalar` (hoặc thuật toán lát cắt vàng) để tìm tọa độ cực trị chính xác đến $10^{-13}$, sau đó thử nhận diện hằng số đẹp (ví dụ nhận ra `1.5707963267949` chính là `pi/2`).
   * **Bước 3 (Giải tích SymPy):** Tự động tính đạo hàm $f'(x)$, giải phương trình $f'(x) = 0$ trên $\mathbb{R}$ và xét dấu đạo hàm cấp hai $f''(x)$ để kết luận cực đại/cực tiểu chính xác.

5. **`nghiem`**
   * **Nghiệm thực:** Tìm các điểm $f(x)=0$ trực tiếp trên lưới và phát hiện các khoảng đổi dấu $(f(a)\cdot f(b) < 0)$, sau đó dùng phương pháp chia đôi (Bisection) tinh chỉnh nghiệm đến $10^{-15}$ (có cơ chế lọc bỏ nghiệm giả tại các điểm gián đoạn/tiệm cận đứng).
   * **Nghiệm phức:** Nếu có SymPy, giải tìm **toàn bộ nghiệm trong tập số phức $\mathbb{C}$** (dùng `solveset` hoặc `Poly.nroots`). Nếu phương trình siêu việt quá phức tạp, tự động chuyển sang lưới khởi tạo **Newton-Raphson trên mặt phẳng phức** để săn tìm nghiệm phức.

6. **`gioihan <x0>`**
   * Tính giới hạn phải $\lim_{x \to x_0^+} f(x)$, giới hạn trái $\lim_{x \to x_0^-} f(x)$ và kết luận sự tồn tại của giới hạn hai phía.
   * Hỗ trợ $x_0$ là phân số (`1/3`), hằng số (`pi/2`) hoặc vô cực (`inf`, `-inf`).
   * Tự động phát hiện và thông báo nếu $x_0$ là **tiệm cận đứng** hoặc **lỗ thủng khử được** (ví dụ $\frac{x^2-1}{x-1}$ tại $x=1$).

7. **`tiemcan`**
   * Tự động quét toàn bộ điểm lỗi/vô cực trên lưới để xác định **Tiệm cận đứng** ($x = x_0$).
   * Tính giới hạn tại $\pm\infty$ để tìm **Tiệm cận ngang** ($y = y_0$).
   * Nếu $f(x) \to \pm\infty$ tuyến tính, tự động tính $m = \lim \frac{f(x)}{x}$ và $b = \lim (f(x) - mx)$ để tìm phương trình **Tiệm cận xiên** ($y = mx + b$).

8. **`chitiet <#>`**
   * Soi mọi thông tin của một dòng cụ thể theo số thứ tự `#`: kiểu Python gốc, dạng cực ($r, \theta$) của số phức, biểu diễn thập phân vô hạn tuần hoàn (ví dụ `1/7 = 0.(142857)` kèm độ dài chu kỳ), phân tích thừa số nguyên tố, số ước/tổng ước, hệ nhị phân/thập lục phân, và liệt kê toàn bộ nhãn (kể cả nhãn nặng `⏱`) đang đúng tại dòng đó.

---

## 💻 Bảng tổng hợp Lệnh trong chế độ tương tác (REPL)

Bạn có thể gõ nhiều lệnh trên cùng một dòng ngăn cách bởi dấu chấm phẩy `;` (ví dụ: `dat step 0.1 ; cuctri`).

| Lệnh | Bí danh | Cú pháp & Chức năng |
| :--- | :--- | :--- |
| **`nhap`** | `input` | Nhập lại tương tác `start`, `end`, `step`. |
| **`dat`** | `set` | Đặt nhanh một thông số miền: `dat start -inf`, `dat step 0.25`. |
| **`mien`** | — | Xem thông tin chi tiết về miền hiện tại và số lượng điểm lưới. |
| **`pt`** | `eq`, `phuongtrinh` | Gõ `pt` để xem danh sách hàm đã đăng ký; `pt <số\|tên>` để chọn; `pt <biểu_thức>` (hoặc `pt moi <ct>`) để nhập mới. |
| **`chay`** | `run`, `tinh` | Chạy lại phép tính trên lưới. |
| **`ds`** | `show`, `list`, `xem` | Xem bảng kết quả: `ds` (trang 1), `ds all` (tất cả), `ds 20` (20 dòng đầu), `ds -10` (10 dòng cuối), `ds 15:30` (dòng 15→30). |
| **`n` / `p`** | `next` / `prev` | Chuyển sang trang tiếp theo / trang trước đó của bảng kết quả. |
| **`chitiet`** | `info`, `soi` | Soi đầy đủ tính chất của dòng thứ `#`: `chitiet 7`. |
| **`loc`** | `filter` | Lọc kết quả theo biểu thức: `loc prime`, `loc off` (bỏ lọc). |
| **`kieu`** | `types`, `thongke`, `stats` | Thống kê phân bố kiểu số (biểu đồ thanh ngang), số lượng $\exists / \nexists$, $\checkmark / \times$ và tần suất nhãn. |
| **`nhan`** | `tags` | Liệt kê toàn bộ nhãn lọc hợp lệ. Có thể tìm theo từ khóa: `nhan phuc`. |
| **`min` / `max` / `minmax`** | — | Tìm giá trị nhỏ nhất / lớn nhất `[y \| re \| im \| abs \| arg]`. |
| **`bbt`** | `bangbienthien`, `bienthien`, `table` | Lập bảng biến thiên của hàm số trên miền đang xét. |
| **`bpt`** | `tapnghiem`, `sol` | Giải tập nghiệm bất phương trình (`bpt` hoặc `bpt <biểu_thức>`). |
| **`cuctri`** | `extrema`, `ct` | Khảo sát cực trị địa phương, cực trị liên tục và điểm dừng giải tích. |
| **`nghiem`** | `roots` | Tìm toàn bộ nghiệm thực và nghiệm phức (hoặc các điểm biên của bpt). |
| **`gioihan`** | `limit`, `lim` | Tính giới hạn tại $x_0$: `gioihan 0`, `gioihan inf`, `gioihan pi/2`. |
| **`tiemcan`** | `asymptote` | Tìm tất cả tiệm cận đứng, ngang, xiên của hàm số. |
| **`cauhinh`** | `config`, `cfg` | Xem toàn bộ cấu hình (`cauhinh`) hoặc đổi giá trị (`cauhinh backend mp`). |
| **`manhinh`** | `man`, `screen`, `size` | Xem số cột/hàng terminal, bit mỗi dòng, trạng thái luồng nền và thước kẻ kiểm tra. |
| **`ve`** | `redraw`, `refresh` | Vẽ lại bảng/kết quả vừa xem cho khớp kích thước cửa sổ mới. |
| **`xuat`** | `export` | Xuất kết quả (đang lọc) ra file: `.xlsx`, `.csv`, `.tsv`, `.json`, `.html`, `.md`, `.pkl`, `.txt`. |
| **`thuvien`** | `libs` | Kiểm tra phiên bản Python và các thư viện toán học đã cài. |
| **`batdau`** | `tour`, `start` | Xem hướng dẫn bắt đầu nhanh 5 bước có ví dụ. |
| **`vd`** | — | Xem nhanh danh sách các ví dụ mẫu (`help vidu`). |
| **`help`** | `h`, `?`, `huongdan`, `hd` | Xem trợ giúp tổng quan hoặc theo chủ đề: `help bang`, `help mien`, `help pt`, `help bbt`, `help bpt`, `help kieu`, `help loc`, `help ham`, `help hang`, `help phantich`, `help cauhinh`, `help backend`, `help nhan`... |
| **`thoat`** | `exit`, `quit`, `q`, `bye`, `thoát` | Thoát chương trình. |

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
   * Biết **chắc chắn 100%** một số là vô tỉ, đại số hay siêu việt (gắn nhãn `vo_ti_chac`, `dai_so`, `sieu_viet`).
   * *Lưu ý:* Tốc độ chậm hơn `py` và `mp`, nên dùng với lưới có số lượng điểm vừa phải.

---

## 🛠️ Cấu hình tùy chỉnh (`CauHinh`)

Bạn có thể sửa trực tiếp trong dataclass `CauHinh` ở đầu file code hoặc đổi nóng trong lúc chạy bằng lệnh `cauhinh <khóa> <giá_trị>` (hỗ trợ `on`/`off`, `auto` cho kích thước màn hình):

| Khóa cấu hình | Mặc định | Ý nghĩa |
| :--- | :--- | :--- |
| `start_mac_dinh` | `"-inf"` | Giá trị `start` mặc định khi bấm Enter. |
| `end_mac_dinh` | `"inf"` | Giá trị `end` mặc định khi bấm Enter. |
| `step_mac_dinh` | `"1"` | Bước nhảy `step` mặc định. |
| `backend` | `"py"` | Bộ máy tính toán: `"py"`, `"mp"`, hoặc `"sym"`. |
| `che_do` | `"tu_dong"` | `"thuc"` (chỉ số thực), `"tu_dong"` (tự sang phức nếu ngoài miền thực như $\sqrt{-1}$), `"phuc"` (luôn tính trên $\mathbb{C}$). |
| `dps` | `50` | Số chữ số thập phân có nghĩa cho backend `mp` và `sym`. |
| `dung_sai` | `1e-12` | Ngưỡng sai số nhận diện số thực dấu phẩy động là số nguyên, số 0 hoặc phân số. |
| `max_mau` | `10000` | Mẫu số lớn nhất khi xấp xỉ số thập phân về phân số. |
| `log_mac_dinh` | `"e"` | Cơ số mặc định của hàm `log(x)` 1 tham số: `"e"` (`ln`) hoặc `"10"` (`lg`). |
| `chia_chinh_xac` | `True` | `True`: phép chia hai số nguyên tạo ra `Fraction` (ví dụ `1/3`). `False`: chia ra `float`. |
| `hang_thap_phan_chinh_xac` | `True` | `True`: hằng số `0.1` trong biểu thức được hiểu chính xác là `Fraction(1, 10)`. |
| `x_dang_phan_so` | `True` | Truyền biến `x` không nguyên vào hàm dưới dạng `Fraction` chính xác. |
| `can_bac_le_thuc` | `True` | Ở chế độ `thuc`, `(-8)**(1/3)` trả về nghiệm thực `-2` thay vì báo lỗi. |
| `cua_so_vo_cuc` | `"20"` | Nửa độ rộng lưới số học thay thế khi đầu mút là $\pm\infty$. |
| `diem_tiem_can` | `True` | Tự động chèn các điểm $\pm 10^k$ khi khảo sát tới $\pm\infty$. |
| `muc_tiem_can` | `(2, 3, 4, 6, 9, 12)` | Danh sách bậc lũy thừa $10^k$ cho điểm tiệm cận. |
| `so_diem_toi_da` | `2_000_000` | Giới hạn số điểm lưới tối đa để tránh tràn RAM. |
| `so_chu_so` | `12` | Số chữ số có nghĩa hiển thị trên bảng. |
| `mau` | `True` | Bật/tắt tô màu ANSI. |
| `kich_thuoc_trang` | `40` | Số dòng hiển thị trên mỗi trang khi `trang_tu_dong = False`. |
| `trang_tu_dong` | `True` | Tự tính số dòng mỗi trang theo chiều cao cửa sổ terminal. |
| `rong_man_hinh` | `0` | `0` = tự đo số cột terminal; `>0` = ép cứng số cột (bí danh `rong`, `cot`). |
| `hang_man_hinh` | `0` | `0` = tự đo số hàng terminal; `>0` = ép cứng số hàng (bí danh `hang`). |
| `rong_khong_tty` | `110` | Số cột mặc định khi đầu ra là pipe hoặc file. |
| `rong_toi_da` | `240` | Số cột hiển thị tối đa. |
| `theo_doi_man_hinh` | `True` | Bật luồng nền theo dõi đổi kích thước cửa sổ (`SIGWINCH`). |
| `tu_ve_lai` | `False` | Tự động vẽ lại bảng vừa xem ngay khi cửa sổ đổi cỡ. |
| `cot_dac_diem` | `True` | Bật/tắt cột `đặc điểm` trong bảng kết quả. |
| `dung_pandas` | `True` | Dùng `pandas` để in bảng, thống kê và xuất file (tự tắt nếu chưa cài `pandas`). |
| `tu_chay` | `True` | Tự động tính lại ngay khi thay đổi miền, phương trình hoặc cấu hình tính toán. |
| `thoi_gian_sympy` | `20.0` | Thời gian tối đa (giây) cho mỗi phép tính `sympy`. |
| `so_cuc_tri_toi_da` | `60` | Số cực trị địa phương tối đa hiển thị ở lệnh `cuctri`. |

---

## 📚 Thư viện Hàm số & Hằng số tích hợp sẵn

Gõ `help ham` trong chương trình để xem danh sách đầy đủ hơn 100 hàm có sẵn:

* **Lượng giác & Hyperbolic:** `sin`, `cos`, `tan` (`tg`), `cot` (`cotg`, `ctg`), `sec`, `csc`, `asin` (`arcsin`), `acos` (`arccos`), `atan` (`arctan`, `arctg`), `atan2`, `hypot`, `sinh` (`sh`), `cosh` (`ch`), `tanh` (`th`), `asinh`, `acosh`, `atanh`, `sech`, `csch`, `coth`, `asech`, `acsch`, `acoth`, `asec`, `acsc`, `acot`, `sinpi`, `cospi`, `sinc`, `nsinc`, `degrees` (`deg`), `radians` (`rad`).
* **Mũ, Căn & Logarit:** `exp` (`mu`), `expm1`, `exp2`, `exp10`, `ln`, `log(x, b)`, `lg` (`log10`), `log2`, `log1p`, `logb`, `sqrt` (`sqr`, `can`), `cbrt`, `root(x, n)` (`nthroot`).
* **Làm tròn, Dấu & Thống kê:** `abs` (`tuyet_doi`), `sign` (`sgn`), `floor` (`phan_nguyen`), `ceil` (`ceiling`), `trunc`, `frac` (phần lẻ), `lam_tron` (`round_half_up`), `heaviside`, `mean` (`tbc`, `tb`), `fsum`, `prod`, `median`, `stdev`, `variance`.
* **Số phức & Đa trị:** `re` (`real`), `im` (`imag`), `conj` (`conjugate`), `arg` (`argument`, `phase`), `norm` (`chuan`), `cis(t)` ($e^{it}$), `rect(r, t)`, `polar(z)`, `pm(v)`, `cac_gia_tri(...)`.
* **Số học & Tổ hợp:** `factorial` (`fact`, `giai_thua`), `fact2` ($n!!$), `comb` (`binomial`, `to_hop`), `perm` (`chinh_hop`), `gcd` (`ucln`), `lcm` (`bcnn`), `isqrt`, `fib` (Fibonacci), `lucas`, `isprime` (`nguyen_to`), `nextprime`, `prevprime`, `totient` ($\varphi(n)$ Euler), `so_uoc` ($\tau(n)$), `tong_uoc` ($\sigma(n)$), `mobius` ($\mu(n)$), `tong_chu_so`, `dao_so`, `phan_hoach` ($p(n)$), `mod`, `fmod`.
* **Hàm Toán học Đặc biệt:** `gamma` (`gamma_ham`), `loggamma` (`lgamma`, `ln_gamma`), `digamma`, `psi`, `beta`, `zeta` (Riemann Zeta), `erf`, `erfc`, `erfi`, `erfinv`, `lambertw` (Lambert W), `besselj`, `bessely`, `besseli`, `besselk`, `hankel1`, `hankel2`, `airyai`, `airybi`, `ellipk`, `ellipe`, `ellipf`, `agm`, `legendre`, `chebyt`, `chebyu`, `hermite`, `laguerre`, `gammainc`, `expint`, `ei`, `li`, `si`, `ci`, `shi`, `chi`, `fresnels`, `fresnelc`, `polylog`, `hyp2f1`, `hyp1f1`, `hyp0f1`, `bernoulli`, `eulernum`, `harmonic`, `bell`, `stirling1`, `stirling2`, `dirichlet_eta`, `lerchphi`, `catalan_n`, `clausen`, `kleinj`, `barnesg`.
* **Giải tích số (dùng `lambda`):**
  * `dao_ham(lambda t: ..., x0, n=1)` (bí danh `diff`): Đạo hàm cấp $n$ tại $x_0$.
  * `tich_phan(lambda t: ..., a, b)` (bí danh `integral`): Tích phân xác định $\int_a^b f(t)\,dt$ (hỗ trợ cận $\pm\infty$).
  * `gioi_han(lambda t: ..., x0, huong=0)` (bí danh `limit`): Giới hạn số tại $x_0$.
  * `sigma(lambda k: ..., a, b)`: Tổng hữu hạn $\sum_{k=a}^b f(k)$.
  * `tich(lambda k: ..., a, b)`: Tích hữu hạn $\prod_{k=a}^b f(k)$.
  * `tong_vo_han(lambda k: ..., a=1)`: Tổng chuỗi vô hạn $\sum_{k=a}^\infty f(k)$.
  * `lap(f, n, x0)`: Lặp hàm $f(f(\dots f(x_0)))$ $n$ lần.
  * `nghiem_so(f, x0)`: Tìm nghiệm gần $x_0$.
* **Hằng số & Module:** `pi` ($\pi$), `e`, `tau` ($2\pi$), `phi` (tỉ lệ vàng $\frac{1+\sqrt{5}}{2}$), `i` / `j` (đơn vị ảo), `inf`, `nan`, `euler_gamma` ($\gamma$), `catalan`, `glaisher`, `khinchin`, `apery` ($\zeta(3)$), cùng các module `math`, `cmath`, `statistics`, `itertools`, `functools`, `operator`, `fractions`, `decimal`, `np` (`numpy`), `sp` (`scipy.special`), `mp` (`mpmath`), `sy` (`sympy`).

---

## 🎯 Ví dụ thực chiến

### Ví dụ 1: Săn số nguyên tố từ đa thức Euler $f(x) = x^2 + x + 41$
```text
» pt x^2 + x + 41
» dat start 0 ; dat end 50 ; dat step 1
» loc prime
» kieu
```
*Kết quả:* Lọc ra toàn bộ các dòng mà $f(x)$ cho ra số nguyên tố (thử thêm `loc twin_prime` để lọc nguyên tố sinh đôi), kèm thống kê tỷ lệ phần trăm số nguyên tố xuất hiện.

### Ví dụ 2: Khảo sát hàm phân thức có tiệm cận xiên và lập bảng biến thiên
```text
» pt (x^2 + 1)/(x - 2)
» dat start -inf ; dat end inf ; dat step 1
» bbt
» tiemcan
» gioihan 2
```
*Kết quả:* Lập bảng biến thiên đầy đủ, chỉ ra tiệm cận đứng $x = 2$ (trái $\to -\infty$, phải $\to +\infty$) và tiệm cận xiên $y = x + 2$ khi $x \to \pm\infty$.

### Ví dụ 3: Giải bất phương trình kép & lọc điểm thỏa
```text
» pt 1 < x^2 <= 9
» dat start -5 ; dat end 5 ; dat step 1
» ds
» bpt
» loc thoa
```
*Kết quả:* Bảng hiển thị cột `thỏa` (`✓`/`✗`), lệnh `bpt` cho tập nghiệm chính xác `x ∈ [-3; -1) ∪ (1; 3]`, và `loc thoa` chỉ giữ lại các điểm thỏa mãn.

### Ví dụ 4: Giải phương trình bậc 5 tìm cả nghiệm thực lẫn nghiệm phức
```text
» pt x^5 - x + 1 = 0
» nghiem
```
*Kết quả:* Tìm được 1 nghiệm thực $x \approx -1.16730397826142$ và đầy đủ 4 nghiệm phức liên hợp còn lại.

### Ví dụ 5: Khảo sát hàm đa trị $\pm\sqrt{x}$ trên toàn trục số & soi chi tiết
```text
» pt pm(sqrt(x))
» dat start -4 ; dat end 4 ; dat step 1
» ds all
» chitiet 1
```
*Kết quả:* Mỗi giá trị $x$ sinh ra 2 dòng (`nhánh 0` và `nhánh 1`); với $x < 0$ tự động chuyển sang cặp số thuần ảo $\pm i\sqrt{|x|}$, và `chitiet 1` hiển thị toàn bộ thông số dạng cực, kiểu gốc và các nhãn đúng của dòng đầu tiên.
