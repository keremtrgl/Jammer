"""
jammer_sim.py
=============

Yazılımsal (DSP düzeyinde) bir SİNYAL KARIŞTIRMA (jamming) SİMÜLASYONU.

Bu betik hiçbir radyo frekansı YAYMAZ ve gerçek bir donanımı sürmez.
Tamamı bilgisayarda, örneklenmiş (sampled) sinyaller üzerinde çalışan
matematiksel bir modeldir. Amaç, bir haberleşme bağlantısının farklı
karıştırma (jamming) türlerinden nasıl etkilendiğini sayısal olarak
göstermektir: karıştırıcı/sinyal oranı (J/S) arttıkça bit hata oranının
(BER) nasıl bozulduğu, ve bazı korunma yöntemlerinin (ör. frekans atlama)
bu etkiyi nasıl azalttığı.

Model: temel bant BPSK bağlantısının bir taşıyıcı üzerine taşınması,
kanala ısıl gürültü (AWGN) ve bir karıştırıcı eklenmesi, alıcıda eşevreli
(coherent) demodülasyon ile bitlerin geri kazanılması.

Çalıştırma:
    python3 jammer_sim.py

Üretilenler: ./ciktilar/ altında PNG grafikleri ve konsola özet tablo.
"""

from __future__ import annotations

import os
from dataclasses import dataclass

import numpy as np
from scipy import signal
from scipy.special import erfc

import matplotlib
matplotlib.use("Agg")  # ekransız (başsız) ortamda da çalışsın
import matplotlib.pyplot as plt


# Tekrarlanabilirlik için sabit tohum (aynı sonuçlar üretilsin)
RNG = np.random.default_rng(20260101)

CIKTI_KLASORU = "ciktilar"


# --------------------------------------------------------------------------
# Sistem parametreleri
# --------------------------------------------------------------------------
@dataclass
class Sistem:
    """Haberleşme bağlantısının örnekleme ve modülasyon parametreleri."""
    fs: float = 200_000.0       # örnekleme frekansı [örnek/s]
    fc: float = 20_000.0        # taşıyıcı frekansı [Hz]
    Rb: float = 2_000.0         # bit hızı [bit/s]  -> sembol = bit (BPSK)
    sps: int = 100              # sembol başına örnek (fs / Rb)

    def __post_init__(self):
        # Tutarlılık kontrolü: fs = Rb * sps olmalı
        assert abs(self.fs - self.Rb * self.sps) < 1e-6, "fs, Rb*sps olmalı"

    @property
    def Ts(self) -> float:
        """Sembol süresi [s]."""
        return 1.0 / self.Rb


# --------------------------------------------------------------------------
# Verici tarafı (tamamen sayısal, yayın yok)
# --------------------------------------------------------------------------
def bit_uret(n_bit: int) -> np.ndarray:
    """Rastgele {0,1} bit dizisi üret."""
    return RNG.integers(0, 2, size=n_bit)


def bpsk_modulate(bits: np.ndarray, sis: Sistem) -> tuple[np.ndarray, np.ndarray]:
    """
    Bitleri BPSK ile bir taşıyıcı üzerine taşı.

    0 -> -1, 1 -> +1 (NRZ, dikdörtgen darbe), ardından taşıyıcı ile çarp:
        x(t) = d(t) * cos(2*pi*fc*t)

    Döndürür: (x, t)  örneklenmiş taşıyıcı sinyali ve zaman ekseni.
    """
    semboller = 2 * bits - 1                      # {0,1} -> {-1,+1}
    d = np.repeat(semboller, sis.sps).astype(float)  # her sembolü sps kez tekrarla
    t = np.arange(d.size) / sis.fs
    tasiyici = np.cos(2 * np.pi * sis.fc * t)
    x = d * tasiyici
    return x, t


def sinyal_gucu(x: np.ndarray) -> float:
    """Ortalama güç (örnek bazında)."""
    return float(np.mean(x ** 2))


# --------------------------------------------------------------------------
# Karıştırıcı (jammer) türleri - hepsi sadece eklenen bir parazit örüntüsü
# --------------------------------------------------------------------------
def jammer_barrage(n: int, sis: Sistem, bant_genisligi: float) -> np.ndarray:
    """
    Baraj (geniş bant gürültü) karıştırıcı.

    Taşıyıcı etrafında [fc-B, fc+B] bandına band-geçiren filtrelenmiş beyaz
    Gauss gürültüsü. Enerjiyi geniş bir banda yayar; birim güce ölçeklenir.
    """
    gurultu = RNG.standard_normal(n)
    nyq = sis.fs / 2.0
    dusuk = max(sis.fc - bant_genisligi, 500.0) / nyq
    yuksek = min(sis.fc + bant_genisligi, nyq - 500.0) / nyq
    sos = signal.butter(6, [dusuk, yuksek], btype="bandpass", output="sos")
    j = signal.sosfilt(sos, gurultu)
    return j / np.sqrt(sinyal_gucu(j) + 1e-12)   # birim güce normalize et


def jammer_tone(n: int, sis: Sistem, ofset: float | None = None) -> np.ndarray:
    """
    Nokta (tek frekans / CW ton) karıştırıcı.

    Tüm gücünü tek bir frekansa yükler. Gerçekte karıştırıcı kurbanın
    taşıyıcısına faz-kilitli DEĞİLDİR; bu yüzden frekansı taşıyıcıya çok
    yakın ama tam üstü değil seçilir (varsayılan ofset = 0.3*Rb). Böylece
    taşıyıcı ile aradaki vuru (beat), semboller arasında değişen gerçekçi
    bir parazit üretir. Rastgele faz ile; birim güce ölçeklenir.
    """
    if ofset is None:
        ofset = 0.3 * sis.Rb
    t = np.arange(n) / sis.fs
    faz = RNG.uniform(0, 2 * np.pi)
    j = np.cos(2 * np.pi * (sis.fc + ofset) * t + faz)
    return j / np.sqrt(sinyal_gucu(j) + 1e-12)


def jammer_sweep(n: int, sis: Sistem, bant_genisligi: float,
                 tarama_suresi: float = 0.02) -> np.ndarray:
    """
    Tarama (sweep / chirp) karıştırıcı.

    Frekansı [fc-B, fc+B] arasında tekrar tekrar süpüren doğrusal chirp.
    Her an dar bant, ama zaman içinde tüm bandı kapsar; birim güce ölçeklenir.
    """
    t = np.arange(n) / sis.fs
    f0 = max(sis.fc - bant_genisligi, 500.0)
    f1 = min(sis.fc + bant_genisligi, sis.fs / 2.0 - 500.0)
    # testere-dişi (yeniden başlayan) tarama fazı
    yerel_t = np.mod(t, tarama_suresi)
    ani_f = f0 + (f1 - f0) * (yerel_t / tarama_suresi)
    faz = 2 * np.pi * np.cumsum(ani_f) / sis.fs
    j = np.cos(faz)
    return j / np.sqrt(sinyal_gucu(j) + 1e-12)


JAMMER_URETICILERI = {
    "Baraj (geniş bant)": lambda n, sis, B: jammer_barrage(n, sis, B),
    "Nokta (tek ton)":     lambda n, sis, B: jammer_tone(n, sis),
    "Tarama (sweep)":      lambda n, sis, B: jammer_sweep(n, sis, B),
}


# --------------------------------------------------------------------------
# Kanal ve alıcı
# --------------------------------------------------------------------------
def awgn_ekle(x: np.ndarray, snr_db: float) -> np.ndarray:
    """Belirtilen SNR (dB) için ısıl (beyaz Gauss) gürültü ekle."""
    ps = sinyal_gucu(x)
    pn = ps / (10 ** (snr_db / 10.0))
    return x + np.sqrt(pn) * RNG.standard_normal(x.size)


def jammer_ekle(x: np.ndarray, j: np.ndarray, js_db: float) -> np.ndarray:
    """
    Karıştırıcıyı istenen J/S (dB) oranına ölçekleyip sinyale ekle.

    J/S = karıştırıcı gücü / sinyal gücü.
    """
    ps = sinyal_gucu(x)
    pj_hedef = ps * (10 ** (js_db / 10.0))
    j_normal = j / np.sqrt(sinyal_gucu(j) + 1e-12)   # önce birim güç
    return x + np.sqrt(pj_hedef) * j_normal


def bpsk_demodulate(r: np.ndarray, sis: Sistem, n_bit: int) -> np.ndarray:
    """
    Eşevreli (coherent) BPSK alıcı.

    Alınan sinyali taşıyıcı ile çarpar ve her sembol boyunca integre eder
    (dikdörtgen darbe için eşleştirilmiş filtre), sonra işarete göre karar
    verir.
    """
    t = np.arange(r.size) / sis.fs
    taban = r * np.cos(2 * np.pi * sis.fc * t)
    taban = taban[: n_bit * sis.sps].reshape(n_bit, sis.sps)
    karar_istatistigi = taban.sum(axis=1)
    return (karar_istatistigi > 0).astype(int)


def ber_olc(bits_tx: np.ndarray, bits_rx: np.ndarray) -> float:
    """Bit hata oranı."""
    return float(np.mean(bits_tx != bits_rx))


# --------------------------------------------------------------------------
# Deneyler
# --------------------------------------------------------------------------
def ber_vs_js(sis: Sistem, js_db_dizi: np.ndarray, snr_db: float = 12.0,
              n_bit: int = 20_000) -> dict[str, np.ndarray]:
    """
    Her karıştırıcı türü için J/S'ye karşı BER eğrisini hesapla.

    Sabit bir ısıl SNR altında J/S taranır. Ayrıca karıştırıcısız (sadece
    AWGN) teorik BPSK referansı eklenir.
    """
    bits = bit_uret(n_bit)
    x, _ = bpsk_modulate(bits, sis)
    bant = 1.5 * sis.Rb   # sinyal bandından biraz geniş

    sonuclar: dict[str, np.ndarray] = {}
    for isim, uretici in JAMMER_URETICILERI.items():
        egri = []
        for js_db in js_db_dizi:
            r = awgn_ekle(x, snr_db)
            j = uretici(x.size, sis, bant)
            r = jammer_ekle(r, j, js_db)
            bits_rx = bpsk_demodulate(r, sis, n_bit)
            egri.append(ber_olc(bits, bits_rx))
        sonuclar[isim] = np.array(egri)

    # Karıştırıcısız teorik referans: Eb/N0, SNR'den türetilir.
    # Burada sembol başına sps örnek integre edildiği için etkin Eb/N0,
    # örnek-SNR'nin sps katıdır: Eb/N0 = SNR_linear * sps / 2 (yaklaşık).
    snr_lin = 10 ** (snr_db / 10.0)
    ebno = snr_lin * sis.sps / 2.0
    teorik = 0.5 * erfc(np.sqrt(ebno))
    sonuclar["Karıştırıcısız (teorik BPSK)"] = np.full_like(js_db_dizi, teorik, dtype=float)
    return sonuclar


def fhss_demo(sis: Sistem, n_kanal_dizi: list[int], js_db: float = 10.0,
              snr_db: float = 12.0, n_bit: int = 6_000) -> dict[str, list[float]]:
    """
    Frekans atlamalı yayılı spektrum (FHSS) korunma gösterimi.

    Nokta (tek ton) karıştırıcı tek bir kanalda sabit durur. Sinyal N kanal
    arasında atlarsa, karıştırıcı yalnızca ~1/N sembolü bozar. Atlamasız ve
    atlamalı durum için BER karşılaştırılır.
    """
    bant = 1.5 * sis.Rb
    atlamasiz, atlamali = [], []

    for n_kanal in n_kanal_dizi:
        # Kanal merkez frekansları (taşıyıcı etrafında ayrık yuvalar)
        kanal_frek = sis.fc + (np.arange(n_kanal) - n_kanal // 2) * (2.5 * sis.Rb)
        karistirilan_kanal = int(n_kanal // 2)  # karıştırıcı orta kanalda

        bits = bit_uret(n_bit)

        # --- Atlama YOK: tüm semboller karıştırılan kanalda ---
        sis_j = Sistem(fs=sis.fs, fc=float(kanal_frek[karistirilan_kanal]),
                       Rb=sis.Rb, sps=sis.sps)
        x, _ = bpsk_modulate(bits, sis_j)
        r = awgn_ekle(x, snr_db)
        j = jammer_tone(x.size, sis_j)
        r = jammer_ekle(r, j, js_db)
        rx = bpsk_demodulate(r, sis_j, n_bit)
        atlamasiz.append(ber_olc(bits, rx))

        # --- Atlama VAR: her sembol rastgele bir kanalda ---
        hatalar = 0
        atlama_dizisi = RNG.integers(0, n_kanal, size=n_bit)
        for i, bit in enumerate(bits):
            kanal = atlama_dizisi[i]
            s = Sistem(fs=sis.fs, fc=float(kanal_frek[kanal]),
                       Rb=sis.Rb, sps=sis.sps)
            xb, _ = bpsk_modulate(np.array([bit]), s)
            rb = awgn_ekle(xb, snr_db)
            if kanal == karistirilan_kanal:   # sadece bu kanal karıştırılıyor
                jb = jammer_tone(xb.size, s)
                rb = jammer_ekle(rb, jb, js_db)
            rxb = bpsk_demodulate(rb, s, 1)
            hatalar += int(rxb[0] != bit)
        atlamali.append(hatalar / n_bit)

    return {"n_kanal": n_kanal_dizi, "atlamasiz": atlamasiz, "atlamali": atlamali}


# --------------------------------------------------------------------------
# Grafikler
# --------------------------------------------------------------------------
def _klasor_hazirla():
    os.makedirs(CIKTI_KLASORU, exist_ok=True)


def grafik_zaman_domeni(sis: Sistem):
    """Temiz sinyal ve ton ile karıştırılmış sinyalin zaman görünümü."""
    bits = np.array([1, 0, 1, 1, 0])
    x, t = bpsk_modulate(bits, sis)
    j = jammer_tone(x.size, sis)
    r = jammer_ekle(x, j, js_db=6.0)

    fig, eks = plt.subplots(2, 1, figsize=(10, 5.5), sharex=True)
    eks[0].plot(t * 1e3, x, lw=0.8)
    eks[0].set_title("Temiz BPSK taşıyıcı sinyali (5 bit: 1 0 1 1 0)")
    eks[0].set_ylabel("genlik")
    eks[1].plot(t * 1e3, r, lw=0.8, color="crimson")
    eks[1].set_title("Ton (nokta) karıştırıcı eklenmiş sinyal (J/S = 6 dB)")
    eks[1].set_xlabel("zaman [ms]")
    eks[1].set_ylabel("genlik")
    for e in eks:
        e.grid(alpha=0.3)
    fig.tight_layout()
    yol = os.path.join(CIKTI_KLASORU, "01_zaman_domeni.png")
    fig.savefig(yol, dpi=130)
    plt.close(fig)
    return yol


def grafik_frekans_domeni(sis: Sistem):
    """Sinyal ve üç karıştırıcı türünün güç spektrumu (PSD)."""
    bits = bit_uret(4000)
    x, _ = bpsk_modulate(bits, sis)
    bant = 1.5 * sis.Rb

    fig, eks = plt.subplots(2, 2, figsize=(11, 7))
    eks = eks.ravel()

    def psd(ax, veri, baslik, renk):
        f, pxx = signal.welch(veri, fs=sis.fs, nperseg=4096)
        ax.semilogy(f / 1e3, pxx, color=renk, lw=1.1)
        ax.set_title(baslik)
        ax.set_xlabel("frekans [kHz]")
        ax.set_ylabel("PSD")
        ax.set_xlim(0, sis.fs / 2 / 1e3)
        ax.grid(alpha=0.3)

    psd(eks[0], x, "Haberleşme sinyali (BPSK)", "navy")
    psd(eks[1], jammer_barrage(x.size, sis, bant), "Baraj (geniş bant) karıştırıcı", "darkorange")
    psd(eks[2], jammer_tone(x.size, sis), "Nokta (tek ton) karıştırıcı", "crimson")
    psd(eks[3], jammer_sweep(x.size, sis, bant), "Tarama (sweep) karıştırıcı", "green")

    fig.suptitle("Frekans domeninde sinyal ve karıştırıcı türleri", fontsize=13)
    fig.tight_layout()
    yol = os.path.join(CIKTI_KLASORU, "02_frekans_domeni.png")
    fig.savefig(yol, dpi=130)
    plt.close(fig)
    return yol


def grafik_sweep_spektrogram(sis: Sistem):
    """Tarama karıştırıcının zaman-frekans (spektrogram) görünümü."""
    n = int(0.08 * sis.fs)
    j = jammer_sweep(n, sis, bant_genisligi=1.5 * sis.Rb, tarama_suresi=0.02)
    f, t, Sxx = signal.spectrogram(j, fs=sis.fs, nperseg=512, noverlap=400)
    fig, ax = plt.subplots(figsize=(9, 4.5))
    ax.pcolormesh(t * 1e3, f / 1e3, 10 * np.log10(Sxx + 1e-12), shading="gouraud")
    ax.set_title("Tarama (sweep) karıştırıcının spektrogramı")
    ax.set_xlabel("zaman [ms]")
    ax.set_ylabel("frekans [kHz]")
    fig.tight_layout()
    yol = os.path.join(CIKTI_KLASORU, "03_sweep_spektrogram.png")
    fig.savefig(yol, dpi=130)
    plt.close(fig)
    return yol


def grafik_ber_vs_js(sis: Sistem, js_db_dizi: np.ndarray, sonuclar: dict):
    """J/S'ye karşı BER eğrileri."""
    fig, ax = plt.subplots(figsize=(9, 5.5))
    stiller = {
        "Baraj (geniş bant)": ("darkorange", "o-"),
        "Nokta (tek ton)": ("crimson", "s-"),
        "Tarama (sweep)": ("green", "^-"),
        "Karıştırıcısız (teorik BPSK)": ("gray", "--"),
    }
    for isim, egri in sonuclar.items():
        renk, stil = stiller.get(isim, ("black", "-"))
        ber = np.clip(egri, 1e-5, 1.0)  # log ekseni için taban
        ax.semilogy(js_db_dizi, ber, stil, color=renk, label=isim, lw=1.3, ms=4)
    ax.set_title("Karıştırıcı/Sinyal oranına (J/S) karşı Bit Hata Oranı (BER)")
    ax.set_xlabel("J/S [dB]")
    ax.set_ylabel("BER")
    ax.grid(alpha=0.3, which="both")
    ax.legend()
    fig.tight_layout()
    yol = os.path.join(CIKTI_KLASORU, "04_ber_vs_js.png")
    fig.savefig(yol, dpi=130)
    plt.close(fig)
    return yol


def grafik_fhss(sis: Sistem, fhss: dict):
    """FHSS korunma gösterimi: atlamalı vs atlamasız BER."""
    n_kanal = fhss["n_kanal"]
    x = np.arange(len(n_kanal))
    genislik = 0.38
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.bar(x - genislik / 2, np.clip(fhss["atlamasiz"], 1e-5, 1), genislik,
           label="Atlama yok", color="crimson")
    ax.bar(x + genislik / 2, np.clip(fhss["atlamali"], 1e-5, 1), genislik,
           label="Frekans atlamalı (FHSS)", color="seagreen")
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels([str(k) for k in n_kanal])
    ax.set_xlabel("kanal sayısı (N)")
    ax.set_ylabel("BER")
    ax.set_title("FHSS korunması: nokta karıştırıcıya karşı BER (J/S = 10 dB)")
    ax.grid(alpha=0.3, axis="y", which="both")
    ax.legend()
    fig.tight_layout()
    yol = os.path.join(CIKTI_KLASORU, "05_fhss_korunma.png")
    fig.savefig(yol, dpi=130)
    plt.close(fig)
    return yol


# --------------------------------------------------------------------------
# Ana akış
# --------------------------------------------------------------------------
def main():
    sis = Sistem()
    _klasor_hazirla()

    print("=" * 68)
    print(" YAZILIMSAL JAMMING (SİNYAL KARIŞTIRMA) SİMÜLASYONU")
    print("=" * 68)
    print(f" Örnekleme frekansı fs = {sis.fs/1e3:.0f} kHz")
    print(f" Taşıyıcı frekansı  fc = {sis.fc/1e3:.0f} kHz")
    print(f" Bit hızı          Rb = {sis.Rb/1e3:.0f} kbit/s   (BPSK)")
    print(f" Sembol başına örnek   = {sis.sps}")
    print("-" * 68)

    # 1) Zaman ve frekans domeni görselleri
    p1 = grafik_zaman_domeni(sis)
    p2 = grafik_frekans_domeni(sis)
    p3 = grafik_sweep_spektrogram(sis)
    print(f" [grafik] {p1}")
    print(f" [grafik] {p2}")
    print(f" [grafik] {p3}")

    # 2) BER vs J/S
    js_db_dizi = np.arange(-6, 21, 2.0)
    sonuclar = ber_vs_js(sis, js_db_dizi, snr_db=12.0, n_bit=20_000)
    p4 = grafik_ber_vs_js(sis, js_db_dizi, sonuclar)
    print(f" [grafik] {p4}")

    print("-" * 68)
    print(" J/S'ye karşı BER (sabit ısıl SNR = 12 dB):")
    basliklar = ["J/S[dB]"] + list(sonuclar.keys())
    print("  " + "  ".join(f"{b:>14.14}" for b in basliklar))
    for i, js in enumerate(js_db_dizi):
        satir = [f"{js:>14.1f}"]
        for isim in sonuclar:
            satir.append(f"{sonuclar[isim][i]:>14.4f}")
        print("  " + "  ".join(satir))

    # 3) FHSS korunma gösterimi
    print("-" * 68)
    print(" FHSS (frekans atlama) korunma gösterimi hesaplanıyor...")
    fhss = fhss_demo(sis, n_kanal_dizi=[2, 4, 8, 16], js_db=10.0, snr_db=12.0)
    p5 = grafik_fhss(sis, fhss)
    print(f" [grafik] {p5}")
    print("  Kanal   Atlama yok BER   FHSS BER")
    for i, k in enumerate(fhss["n_kanal"]):
        print(f"  {k:>5d}   {fhss['atlamasiz'][i]:>12.4f}   {fhss['atlamali'][i]:>8.4f}")

    print("=" * 68)
    print(" Bitti. Tüm grafikler ./%s/ klasörüne yazıldı." % CIKTI_KLASORU)
    print("=" * 68)


if __name__ == "__main__":
    main()
