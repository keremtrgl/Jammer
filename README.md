# Jammer — Yazılımsal Sinyal Karıştırma (Jamming) Simülasyonu

Bu depo, bir haberleşme bağlantısının **sinyal karıştırma (jamming)**
etkisinden nasıl etkilendiğini gösteren, tamamen **yazılımsal (DSP düzeyinde)**
bir simülasyondur. Üniversite dersi / ödevi kapsamında, jamming'in **teorisini**
ve **matematiğini** anlamak için hazırlanmıştır.

> **Önemli:** Bu proje hiçbir radyo sinyali **yaymaz**, hiçbir donanımı
> sürmez ve gerçek bir karıştırıcı cihaz yapımını anlatmaz. Burada olan her
> şey bilgisayarda, örneklenmiş (sampled) dizi dizileri üzerinde yapılan
> matematiksel bir benzetimdir. Gerçek dünyada izinsiz sinyal karıştırmak
> çoğu ülkede **yasa dışıdır**; bu çalışma yalnızca kavramsal/eğitim amaçlıdır
> (bkz. [Yasal ve etik not](#yasal-ve-etik-not)).

---

## 1. Jamming (sinyal karıştırma) nedir, nasıl çalışır?

Bir alıcı, antenine gelen **faydalı sinyali** her zaman bir miktar **gürültü**
içinden çözmeye çalışır. Alıcının bir biti doğru okuyabilmesi, faydalı sinyal
gücünün gürültü + parazit gücüne oranına bağlıdır.

Karıştırma (jamming), bu dengeyi bozmak için **kasıtlı** olarak alıcının
bandına güç basmaktır. Karıştırıcı, kurbanın sinyalini "silmez"; sadece
üzerine o kadar çok enerji ekler ki alıcı artık `+1` ile `-1`'i (yani `1` ile
`0`'ı) ayırt edemez hale gelir. Başarı ölçütü iki orandır:

- **J/S (Jammer/Signal, karıştırıcı/sinyal oranı):** Alıcıda ölçülen
  karıştırıcı gücünün faydalı sinyal gücüne oranı. J/S büyüdükçe karıştırma
  etkisi artar.
- **SNR (Signal-to-Noise, sinyal/gürültü oranı):** Faydalı sinyalin ısıl
  (termal) gürültüye oranı. Karıştırıcı yokken bağlantının doğal kalitesini
  belirler.

Dijital bir bağlantıda sonuç tek bir sayıya iner: **BER (Bit Error Rate,
bit hata oranı)** — gönderilen her 1 bit başına ortalama kaç bitin yanlış
çözüldüğü. Karıştırmanın amacı BER'i, bağlantının taşıyamayacağı kadar
yükseltmektir.

### Modülasyon tarafı (bu simülasyonda)

Simülasyon basit ve net olması için **BPSK** (Binary Phase Shift Keying)
kullanır:

1. Bitler `0 → -1`, `1 → +1` sembollerine çevrilir.
2. Her sembol bir **taşıyıcı** (`cos(2πf_c t)`) ile çarpılarak banda taşınır.
3. Kanalda sinyale **ısıl gürültü** ve **karıştırıcı** eklenir.
4. Alıcı, sinyali aynı taşıyıcıyla çarpıp sembol boyunca **integre eder**
   (dikdörtgen darbe için eşleştirilmiş filtre) ve işarete göre `1/0` kararı
   verir.

---

## 2. Karıştırıcı türleri

Bu simülasyon üç temel **gürültü/parazit tabanlı** karıştırıcıyı modeller.
Üçü de aynı toplam güce sahipken bu gücü farklı şekilde dağıtır:

| Tür | Gücü nasıl dağıtır? | Güçlü yanı | Zayıf yanı |
|-----|---------------------|-----------|------------|
| **Baraj (barrage, geniş bant)** | Tüm banda yayılmış beyaz gürültü | Hedefin tam frekansını bilmeye gerek yok | Güç geniş banda yayıldığı için birim frekansa düşen pay az |
| **Nokta (spot, tek ton)** | Tek bir frekansa (taşıyıcıya çok yakın) | Tüm güç tek noktada → düşük J/S'de bile çok etkili | Hedef frekansı bilmek ve orada kalmak gerekir; atlamalı sisteme karşı zayıf |
| **Tarama (sweep / chirp)** | Bandı tekrar tekrar süpüren dar bant ton | Tek vericiyle geniş bandı dönüşümlü vurur | Her an bandın yalnızca küçük bir kısmındadır; ortalama etki baraja göre düşük |

> Literatürde ayrıca **aldatma (deception) karıştırma** gibi, gürültü yerine
> sahte ama geçerli görünen sinyal üreten türler de vardır. Bu simülasyon
> enerji/gürültü tabanlı karıştırmaya odaklanır.

---

## 3. J/S oranının ve SNR'nin rolü

- **Düşük J/S** (karıştırıcı sinyalden zayıf): Alıcı hâlâ doğru karar verebilir,
  BER düşüktür.
- **Eşik bölgesi** (J/S ≈ 0 dB civarı): BER hızla yükselmeye başlar.
- **Yüksek J/S** (karıştırıcı sinyali bastırır): BER doyuma ulaşır; BER ≈ 0.5
  demek, alıcının artık yazı-tura atmaktan farksız olması demektir.

Karıştırıcısız durumda BPSK'nin teorik hata olasılığı:

```
BER = (1/2) · erfc( sqrt(Eb/N0) )
```

Burada `Eb/N0`, bit başına enerjinin gürültü güç yoğunluğuna oranıdır.
Simülasyondaki "Karıştırıcısız (teorik BPSK)" eğrisi bu formülle çizilir ve
alt sınır referansı olarak kullanılır.

---

## 4. Korunma (anti-jamming) yöntemleri

Simülasyon bir korunma yöntemini somut olarak gösterir; diğerleri kavramsal
olarak açıklanmıştır.

- **FHSS (Frequency-Hopping Spread Spectrum — frekans atlamalı yayılı
  spektrum):** Verici ve alıcı, önceden belirlenmiş gizli bir sıraya göre
  sürekli kanal değiştirir. Nokta karıştırıcı tek bir kanalda kalırsa,
  sinyal `N` kanal arasında atladığında yalnızca ~`1/N` oranında sembol
  karıştırılan kanala denk gelir. **Bu simülasyon bunu sayısal olarak
  gösterir:** kanal sayısı arttıkça BER ~`1/N` ile düşer.
- **DSSS (Direct-Sequence Spread Spectrum — doğrudan dizili yayılı
  spektrum):** Her bit, hızlı bir "chip" koduyla çarpılarak geniş banda
  yayılır; alıcı aynı kodla geri toplar. Karıştırıcı gücü bu işlemde banda
  yayılırken faydalı sinyal yoğunlaşır (işlem kazancı).
- **Hata düzeltme kodları (FEC):** Konvolüsyonel, Reed–Solomon, LDPC gibi
  kodlar, karıştırma yüzünden bozulan bitlerin bir kısmını alıcıda düzeltir;
  bağlantı belli bir BER'e kadar ayakta kalır.
- **Yönlü anten / hüzme yönlendirme (beamforming) ve boş yönlendirme
  (null steering):** Anten örüntüsü faydalı yöne bakacak, karıştırıcı yöne
  "boşluk" (null) oluşturacak şekilde ayarlanır (kavramsal).
- **Frekans/kanal çeşitliliği ve uyarlanabilir güç:** Boş kanala geçmek veya
  gücü artırmak J/S'yi düşürür.

---

## 5. Simülasyon ne gösteriyor? (çıktıların yorumu)

`python3 jammer_sim.py` çalıştırıldığında `ciktilar/` klasörüne şu grafikler
yazılır:

1. **`01_zaman_domeni.png`** — Temiz BPSK sinyali ve üzerine ton karıştırıcı
   eklenmiş hali. Parazit eklendiğinde dalga biçiminin nasıl bozulduğu
   zaman ekseninde görülür.
2. **`02_frekans_domeni.png`** — Sinyalin ve üç karıştırıcının güç spektrumu.
   Baraj gücü banda yayar, nokta tek bir çizgide toplar, tarama ise bant
   boyunca düz bir platoya yayılmış görünür.
3. **`03_sweep_spektrogram.png`** — Tarama karıştırıcının zaman-frekans
   görünümü; frekansın bant içinde tekrar tekrar süpürüldüğü testere-dişi
   deseni.
4. **`04_ber_vs_js.png`** — Asıl sonuç: J/S arttıkça her karıştırıcı türü
   için BER'in yükselişi. Nokta karıştırıcı orta J/S bölgesinde en etkili,
   tarama ise (her an dar bant olduğu için) en az etkili çıkar.
5. **`05_fhss_korunma.png`** — FHSS korunması: kanal sayısı arttıkça aynı
   nokta karıştırıcıya karşı BER'in ~`1/N` ile düşmesi.

Konsola ayrıca J/S–BER tablosu ve FHSS karşılaştırma tablosu yazdırılır.

---

## 6. Kurulum ve çalıştırma

Gereksinimler: Python 3.10+ ve birkaç bilimsel kütüphane.

```bash
# (opsiyonel) sanal ortam
python3 -m venv venv
source venv/bin/activate        # Windows: venv\Scripts\activate

# bağımlılıklar
pip install -r requirements.txt

# simülasyonu çalıştır
python3 jammer_sim.py
```

Çalışma birkaç saniye sürer; sonuçlar `ciktilar/` klasöründe oluşur.
Tekrarlanabilirlik için sabit bir rastgelelik tohumu kullanılır, yani her
çalıştırmada aynı sonuçları alırsınız.

---

## 7. Dosya yapısı

```
jammer/
├── jammer_sim.py      # tüm simülasyon (modülasyon, karıştırıcılar, kanal, ölçüm, grafikler)
├── requirements.txt   # bağımlılıklar
├── README.md          # bu dosya (teori + kullanım)
└── ciktilar/          # üretilen grafikler (çalıştırınca oluşur)
```

`jammer_sim.py` içindeki başlıca bölümler:

- `Sistem` — örnekleme/modülasyon parametreleri.
- `bpsk_modulate` / `bpsk_demodulate` — verici ve eşevreli alıcı.
- `jammer_barrage`, `jammer_tone`, `jammer_sweep` — karıştırıcı türleri.
- `awgn_ekle`, `jammer_ekle` — kanal modeli (ısıl gürültü + J/S ölçekli karıştırıcı).
- `ber_vs_js`, `fhss_demo` — deneyler.
- `grafik_*` — görselleştirmeler.

---

## Yasal ve etik not

Radyo frekans spektrumu düzenlenmiş bir kaynaktır. Haberleşmeyi **kasıtlı
olarak karıştırmak** (acil durum, GPS, hücresel, Wi-Fi vb. dahil) hemen her
ülkede **yasa dışıdır** ve ciddi yaptırımları vardır. Bu depo yalnızca
jamming'in ve ona karşı korunmanın **teorisini** anlamak için bir **yazılım
simülasyonudur**; herhangi bir gerçek vericiyi kontrol etmez ve donanım
üretimi için kullanılamaz.
