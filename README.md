# Ayrık Zamanlı Ses Efekti (Eko/Yankı) ve Kararlılık Analizi

Sinyaller ve Sistemler dersi dönem uygulama ödevi. Geri beslemeli (IIR) bir eko sistemi gerçek bir ses kaydına uygulanır; sistemin Z-dönüşümü türetilir ve kararlılığı **kutup konumları**, **zaman ortamı dalga şekilleri** ve **FFT spektrumları** ile incelenir.

## Sistem

Fark denklemi:

$$y[n] = x[n] + a \cdot y[n-N]$$

- `N`: gecikme (örnek sayısı). Bu projede 0.25 sn, yani 16 kHz'de `N = 4000`.
- `a`: yankı sönümleme katsayısı.

## H(z) türetimi

1. Her iki tarafın Z-dönüşümü alınır. Gecikme çarpmaya dönüşür: $y[n-N] \;\leftrightarrow\; z^{-N}Y(z)$

   $$Y(z) = X(z) + a\,z^{-N}\,Y(z)$$

2. $Y(z)$ ortak parantezine alınır:

   $$Y(z)\,(1 - a\,z^{-N}) = X(z)$$

3. Sistem fonksiyonu:

   $$H(z) = \frac{Y(z)}{X(z)} = \frac{1}{1 - a\,z^{-N}} = \frac{z^N}{z^N - a}$$

Kod, bu türetimi terminale adım adım yazdırır ve `sympy` ile sembolik olarak da doğrular.

## Kutuplar ve kararlılık

- **Sıfırlar:** $z = 0$ noktasında, $N$ katlı.
- **Kutuplar:** $z^N = a$ denkleminden, $|z| = |a|^{1/N}$ yarıçaplı çember üzerinde $N$ tane, eşit aralıklı.
- **Kararlılık koşulu:** Nedensel sistemde tüm kutuplar birim çemberin **içinde** olmalıdır. Bu koşul eko sisteminde $|a| < 1$ demektir.

| `a` | Kutup yarıçapı | Sonuç |
|---|---|---|
| 0.6 | $0.6^{1/N} < 1$ | Kararlı: yankılar söner |
| 1.1 | $1.1^{1/N} > 1$ | Kararsız: yankılar büyür |

Darbe yanıtı $h[n] = a^k$ ($n = kN$ için), diğer yerlerde 0'dır. Kararlılık, $\sum |h[n]|$ toplamının sonlu olması ile aynı şeydir: $a = 0.6$ için $1/(1-a) = 2.5$.

Frekans yanıtı bir **tarak (comb) süzgeçtir**: $|H(e^{j\omega})|$ tepeleri $f = k \cdot f_s/N$ frekanslarında ve değerleri $1/(1-a)$ (a = 0.6 için 2.5), çukurları $1/(1+a)$ (0.625) kadardır. Tepeler arası mesafe $f_s/N = 4$ Hz'dir.

## Sonuçlar

### 1. Kutup-sıfır diyagramı
![Kutup-sıfır diyagramı](1_kutup_sifir.png)

`a = 0.6` için kutuplar birim çemberin içinde, `a = 1.1` için dışında. Gerçek `N = 4000` için kutup yarıçapı 0.99987 ve 1.00002 olur ve birim çemberden gözle ayırt edilemez; bu yüzden grafik **gösterim için `N = 8`** ile çizilmiştir (formül aynıdır: $r = a^{1/N}$).

### 2. Zaman ortamı
![Zaman ortamı](2_zaman.png)

Temiz ses 2 sn sürer. Girişin sonuna 6 sn sessizlik eklenerek yankı kuyruğunun görünmesi sağlanmıştır. `a = 0.6` yankıları söner, `a = 1.1` çıkışı ise giriş bittikten sonra bile büyümeye devam eder.

### 3. Frekans spektrumu (FFT)
![Spektrum](3_spektrum.png)

Eko tarağının dişleri 4 Hz aralıklı olduğu için 0-8000 Hz'lik eksende görünmez; aşağıdaki grafikte yakından görülür.

### 4. Teorik frekans yanıtı
![Teorik H](4_teorik_H.png)

### 5. Deney ve teori
![Deney ve teori](5_deney_vs_teori.png)

$Y(z) = H(z)\,X(z)$ olduğundan, ses kaydının FFT'leri oranı $|Y(f)|/|X(f)|$ teorik $|H(e^{j\omega})|$ eğrisine oturmalıdır. Noktalar eğriyi izler ve teori ile deney uyuşur.

## Dikkat edilmesi gerekenler

- **Kararsız sistemin FFT'si, sistemin frekans yanıtı değildir.** `a = 1.1` için yakınsama bölgesi birim çemberi içermez, yani DTFT yoktur. Spektrum grafiği yalnızca sonlu uzunlukta, büyüyen bir sinyalin FFT'sidir. Teorik $|H|$ grafiği bu yüzden yalnızca `a = 0.6` için çizilmiştir.
- **DC ofset çıkarılır.** Sabit bir ofset her `N` örnekte yeniden yankılanıp biriktiği için ($1/(1-a)$ kat) zaman grafiğini bozar; bu yüzden ses ortalaması sıfıra çekilir.
- `a = 1.1` çıkışı pratikte bir bit sınırı ya da hoparlör sınırı ile kırpılırdı; burada matematiksel model incelenmektedir.

## Kurulum ve çalıştırma

```bash
pip install -r requirements.txt
python3 ayrik_zamanli_ses.py
```

! linux/Ubuntu'da `pip` "externally-managed-environment" hatası verirse:

```bash
sudo apt install python3-numpy python3-scipy python3-matplotlib python3-sounddevice python3-sympy libportaudio2 python3-tk
```

Ses kaynağı sırasıyla şöyle seçilir:

1. Aynı klasörde `ses.wav` varsa onu kullanır (16 bit WAV, mono, 16 kHz önerilir).
2. Yoksa mikrofondan 2 sn kayıt alır ve `ses.wav` olarak kaydeder.
3. Mikrofon açılamazsa sentetik bir test sinyali üretir ve ekrana uyarı yazar.

Kendi kaydınla denemek için `ses.wav` dosyasını silip yerine kendi 2 sn'lik kaydını koyman yeterlidir. Kod `.m4a`, `.mp3` ya da `.ogg` okumaz; `ffmpeg` ile dönüştürebilirsin:

```bash
ffmpeg -i kayit.m4a -ac 1 -ar 16000 -t 2 ses.wav
```

## Çıktılar

| Dosya | İçerik |
|---|---|
| `1_kutup_sifir.png` | Kutup-sıfır diyagramı |
| `2_zaman.png` | Temiz ses ve ekolu seslerin zaman ortamı grafiği |
| `3_spektrum.png` | FFT spektrumları |
| `4_teorik_H.png` | Teorik tarak süzgeç yanıtı |
| `5_deney_vs_teori.png` | $\lvert Y/X \rvert$ ile $\lvert H\rvert$ karşılaştırması |
| `eko_a0.6.wav`, `eko_a1.1.wav` | Dinlemek için ekolu sesler (a = 1.1 gürültülü, sesi kısarak dinle) |

## Kullanılan araçlar

Python, NumPy, SciPy, Matplotlib, SymPy, sounddevice.

Python ücretsiz ve açık kaynaktır, lisans gerektirmez; bu sebeple MATLAB yerine Python ile yapılabildi.
