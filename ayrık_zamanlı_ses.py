"""
SİNYALLER VE SİSTEMLER DERSİ DÖNEM UYGULAMA ÖDEVİ
AYRIK ZAMANLI SES EFEKTİ (EKO/YANKI) VE KARARLILIK ANALİZİ
------------------------------------------
Fark denklemi : y[n] = x[n] + a*y[n-N]
Transfer fn.  : H(z) = 1 / (1 - a*z^-N) = z^N / (z^N - a)

Kurulum: pip install numpy scipy matplotlib sounddevice
Kullanım: 2 sn'lik temiz kaydı 'ses.wav' adıyla bu dosyanın yanına koy.
          Dosya yoksa mikrofondan 2 sn kaydeder; o da olmazsa sentetik sinyal üretir.
"""
import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.io import wavfile
from scipy.signal import lfilter

# ---------------- Parametreler ----------------
FS_REC = 16000        # canlı kayıt örnekleme frekansı (Hz)
SURE = 2.0            # kayıt süresi (sn)
GECIKME_SN = 0.25     # eko gecikmesi (sn)
KUYRUK_SN = 6.0       # girişin sonuna eklenen sessizlik: eko kuyruğu / patlama görünsün
A_KARARLI = 0.6
A_KARARSIZ = 1.1
N_DEMO = 8            # kutup grafiği için küçük N (nedenini yoruma bak)


# ---------------- 1) Ses verisi ----------------
def ses_al():
    if os.path.exists("ses.wav"):
        fs, x = wavfile.read("ses.wav")
    else:
        try:
            import sounddevice as sd
            print("Mikrofon: 2 sn konuş...")
            x = sd.rec(int(SURE * FS_REC), samplerate=FS_REC, channels=1, dtype="int16")
            sd.wait()
            fs = FS_REC
            wavfile.write("ses.wav", fs, x)
        except Exception as e:
            print(f"UYARI: ses alınamadı ({e}); sentetik sinyal kullanılıyor.")
            fs = FS_REC
            t = np.arange(int(SURE * fs)) / fs
            x = np.sin(2 * np.pi * 220 * t) * np.exp(-3 * t) \
                + 0.5 * np.sin(2 * np.pi * 660 * t) * (t < 1.0)
    x = np.asarray(x, dtype=float)
    if x.ndim > 1:                      # stereo ise mono yap
        x = x.mean(axis=1)
    x = x[: int(SURE * fs)]
    x = x / (np.max(np.abs(x)) + 1e-12)  # [-1, 1] aralığına normalle
    print(f"Teşhis: ortalama (DC) = {np.mean(x):+.3f}, "
          f"|x|>0.98 olan örnek oranı = {np.mean(np.abs(x) > 0.98):.1%}")
    x = x - np.mean(x)                   # DC ofseti çıkar (eko bunu 2.5 kat büyütür)
    x = x / (np.max(np.abs(x)) + 1e-12)
    return fs, x


# ---------------- 2) Fark denklemi ----------------
def eko(x, a, N):
    """y[n] = x[n] + a*y[n-N]  (açıkça döngüyle, fark denkleminin birebir kodu)"""
    y = np.zeros(len(x))
    for n in range(len(x)):
        y[n] = x[n] + (a * y[n - N] if n >= N else 0.0)
    return y


def eko_lfilter(x, a, N):
    """Doğrulama: aynı sistem, scipy ile. payda: 1 - a*z^-N"""
    den = np.zeros(N + 1)
    den[0], den[N] = 1.0, -a
    return lfilter([1.0], den, x)


fs, x = ses_al()
N = int(GECIKME_SN * fs)
x_pad = np.concatenate([x, np.zeros(int(KUYRUK_SN * fs))])
t = np.arange(len(x_pad)) / fs

y_ok = eko(x_pad, A_KARARLI, N)
y_bad = eko(x_pad, A_KARARSIZ, N)

# Kendi döngümüzün doğruluğu
assert np.allclose(y_ok, eko_lfilter(x_pad, A_KARARLI, N)), "döngü != lfilter"
print(f"fs={fs} Hz, N={N} örnek ({GECIKME_SN} sn), toplam {len(x_pad)/fs:.1f} sn")
print(f"Kutup yarıçapı |a|^(1/N): a=0.6 -> {A_KARARLI**(1/N):.6f}, "
      f"a=1.1 -> {A_KARARSIZ**(1/N):.6f}")
print(f"Maks. genlik: temiz={np.max(np.abs(x_pad)):.2f}, "
      f"a=0.6 -> {np.max(np.abs(y_ok)):.2f}, a=1.1 -> {np.max(np.abs(y_bad)):.2f}")

# ---------------- 2b) H(z) türetimi ----------------
def hz_turet():
    print("\n--- H(z) türetimi ---")
    print("1) Fark denklemi:  y[n] = x[n] + a*y[n-N]")
    print("2) Z-dönüşümü (gecikme: y[n-N] -> z^-N * Y(z)):  Y = X + a*z^-N * Y")
    print("3) Y'yi topla:     Y * (1 - a*z^-N) = X")
    print("4) H(z) = Y/X = 1 / (1 - a*z^-N) = z^N / (z^N - a)")
    print("5) Kutuplar: z^N = a  ->  |z| = |a|^(1/N)   Sıfırlar: z = 0 (N katlı)")
    print("6) Kararlılık: tüm kutuplar birim çemberin içinde  <=>  |a| < 1")
    try:
        import sympy as sp
        z, a_s, N_s = sp.symbols("z a N", positive=True)
        X, Y = sp.symbols("X Y")
        H = sp.simplify(sp.solve(sp.Eq(Y, X + a_s * z**(-N_s) * Y), Y)[0] / X)
        beklenen = z**N_s / (z**N_s - a_s)
        print("Sympy ile çözüm: H(z) =", H)
        print("Elle türetilenle aynı mı?", sp.simplify(H - beklenen) == 0)
        zz = sp.symbols("z")
        print("N=4 için kutuplar (z^4 = a):", sp.solve(sp.Eq(zz**4, a_s), zz))
    except ImportError:
        print("(sympy kurulu değil, sembolik doğrulama atlandı: sudo apt install python3-sympy)")
    print("---------------------\n")


hz_turet()

# Dinlemek için wav kaydet (a=1.1 için normalle, yoksa kırpılır)
def kaydet(ad, y):
    wavfile.write(ad, fs, (y / np.max(np.abs(y)) * 0.9 * 32767).astype(np.int16))

kaydet("eko_a0.6.wav", y_ok)
kaydet("eko_a1.1.wav", y_bad)

# ---------------- 3a) Kutup-sıfır diyagramı ----------------
# NOT: Gerçek N (örn. 4000) için kutuplar r = a^(1/N) yarıçaplı çember üzerindedir
# ve r ~ 0.9998 / 1.00002 olur: birim çemberden gözle ayırt edilemez.
# Bu yüzden görselleştirme için küçük N_DEMO kullanıyoruz; r = a^(1/N) formülü aynıdır.
fig1, axs = plt.subplots(1, 2, figsize=(11, 5))
for ax, a, ad in zip(axs, (A_KARARLI, A_KARARSIZ), ("kararlı", "kararsız")):
    k = np.arange(N_DEMO)
    kutuplar = a ** (1 / N_DEMO) * np.exp(2j * np.pi * k / N_DEMO)
    th = np.linspace(0, 2 * np.pi, 400)
    ax.plot(np.cos(th), np.sin(th), "k--", lw=1, label="Birim çember")
    ax.plot(kutuplar.real, kutuplar.imag, "rx", ms=10, mew=2, label=f"{N_DEMO} kutup")
    ax.plot(0, 0, "bo", mfc="none", ms=10, label=f"{N_DEMO}. mertebe sıfır (z=0)")
    ax.set_title(f"a = {a} ({ad})  |  kutup yarıçapı = {a**(1/N_DEMO):.3f}")
    ax.set_xlabel("Gerçel"); ax.set_ylabel("Sanal")
    ax.axis("equal"); ax.grid(alpha=.3); ax.legend(loc="lower left", fontsize=8)
fig1.suptitle(f"H(z) = z^N/(z^N - a) kutup-sıfır diyagramı (gösterim için N={N_DEMO})")
fig1.tight_layout(); fig1.savefig("1_kutup_sifir.png", dpi=130)

# ---------------- 3b) Zaman ortamı ----------------
fig2, axs = plt.subplots(3, 1, figsize=(11, 8), sharex=True)
for ax, y, bas in zip(axs, (x_pad, y_ok, y_bad),
                      ("Temiz ses x[n]",
                       f"Eko, a = {A_KARARLI} (kararlı)",
                       f"Eko, a = {A_KARARSIZ} (kararsız)")):
    ax.plot(t, y, lw=.6); ax.set_title(bas); ax.set_ylabel("Genlik"); ax.grid(alpha=.3)
axs[-1].set_xlabel("Zaman (sn)")
fig2.tight_layout(); fig2.savefig("2_zaman.png", dpi=130)

# ---------------- 3c) Frekans spektrumu (FFT) ----------------
def spektrum(y):
    Y = np.fft.rfft(y)
    f = np.fft.rfftfreq(len(y), 1 / fs)
    return f, 20 * np.log10(np.abs(Y) + 1e-12)

fig3, axs = plt.subplots(3, 1, figsize=(11, 8), sharex=True)
for ax, y, bas in zip(axs, (x_pad, y_ok, y_bad),
                      ("Temiz ses |X(f)|", f"Eko a={A_KARARLI} |Y(f)|",
                       f"Eko a={A_KARARSIZ} |Y(f)|")):
    f, S = spektrum(y)
    ax.plot(f, S, lw=.6); ax.set_title(bas); ax.set_ylabel("dB"); ax.grid(alpha=.3)
    ax.set_xlim(0, fs / 2)
axs[-1].set_xlabel("Frekans (Hz)")
fig3.tight_layout(); fig3.savefig("3_spektrum.png", dpi=130)

# ---------------- 3d) Teorik |H(e^jw)|: tarak (comb) süzgeç ----------------
# H(e^jw) = 1/(1 - a e^{-jwN}); tepeler f = k*fs/N, değer 1/(1-a); çukurlar 1/(1+a)
# Yalnızca |a|<1 için geçerli (kararsız sistemde DTFT yoktur: ROC birim çemberi içermez)
f = np.linspace(0, 6 * fs / N, 3000)
w = 2 * np.pi * f / fs
H = 1 / (1 - A_KARARLI * np.exp(-1j * w * N))
fig4, ax = plt.subplots(figsize=(11, 4))
ax.plot(f, np.abs(H))
ax.axhline(1 / (1 - A_KARARLI), color="r", ls="--", lw=.8, label="1/(1-a)")
ax.axhline(1 / (1 + A_KARARLI), color="g", ls="--", lw=.8, label="1/(1+a)")
ax.set_title(f"Teorik |H(e^jw)|, a={A_KARARLI}: tepeler arası fs/N = {fs/N:.1f} Hz")
ax.set_xlabel("Frekans (Hz)"); ax.set_ylabel("|H|"); ax.legend(); ax.grid(alpha=.3)
fig4.tight_layout(); fig4.savefig("4_teorik_H.png", dpi=130)

# ---------------- 3e) Deney vs teori: |Y/X| = |H| ----------------
# Y(z) = H(z) X(z)  =>  |Y(f)|/|X(f)| teorik |H|'ye oturmalı (a=0.6 için)
fy = np.fft.rfftfreq(len(x_pad), 1 / fs)
AX = np.abs(np.fft.rfft(x_pad))
oran = np.abs(np.fft.rfft(y_ok)) / (AX + 1e-12)
ft = np.linspace(0, 40, 4000)
Ht = np.abs(1 / (1 - A_KARARLI * np.exp(-1j * 2 * np.pi * ft / fs * N)))
fig5, ax = plt.subplots(figsize=(11, 4))
# 0 Hz'i (DC'yi çıkardığımız için X~0) ve |X|'i çok küçük binleri atla: 0'a bölme olmasın
m = (fy <= 40) & (fy > 0) & (AX > 1e-3 * AX.max())
ax.plot(fy[m], oran[m], ".", ms=3, label="Deney: |Y(f)|/|X(f)|")
ax.plot(ft, Ht, "r-", lw=1, label="Teori: |H(e^jw)|")
ax.set_title("Deney ile teori uyuşuyor mu? (a=0.6, 0-40 Hz)")
ax.set_xlabel("Frekans (Hz)"); ax.legend(); ax.grid(alpha=.3)
fig5.tight_layout(); fig5.savefig("5_deney_vs_teori.png", dpi=130)

plt.show()
