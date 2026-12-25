# Beyond the Resistance Catalog — Proje raporu

*Klebsiella pneumoniae'de antibiyotik direnci tahmini: soy sızıntısı, kural
karşılaştırması ve denetlenen LLM yorumlaması*

Mehmet Açıkgöz · ATÜ Yazılım Mühendisliği · Aralık 2026

---

## 1. Proje ne iddia ediyor

Literatürde genomdan antibiyotik direnci tahmin eden onlarca çalışma var ve
hepsi yüksek skorlar bildiriyor. Bu proje o skorların **ne kadarının gerçek
olduğunu** ölçüyor.

İki ayrı sorun var:

**Soy sızıntısı.** Bakteriler klonal çoğalıyor — yavru anneyle neredeyse
birebir aynı. Veri tabanları aynı soydan yüzlerce izolat içeriyor. Veriyi
rastgele bölersen bir bakterinin ikizi eğitimde, kendisi testte kalır. Model
direnci değil soyu tanır, skor şişer.

**Zayıf karşılaştırma çizgisi.** Çalışmaların çoğu ML'i hiçbir şeyle
karşılaştırmıyor ya da kötü kurulmuş bir kuralla karşılaştırıyor. Oysa bilinen
direnç genlerine bakan basit bir kural zaten çok iyi iş çıkarabiliyor.

**İddia:** Bu iki etkiyi ayırdığında, "makine öğrenmesi kazancı" diye
raporlanan farkın büyük kısmı ML'den gelmiyor.

İkinci aşamada tahminler bir LLM'e yorumlatılıyor — ve üretilen raporun
doğruluğu otomatik olarak denetleniyor.

### Araştırma soruları

| | Soru | Ölçü |
|---|---|---|
| **RQ1** | ML, bilinen gen kuralını ne kadar geçiyor? | Δ F1, Δ balanced accuracy |
| **RQ2** | Soya göre bölünce skor ne kadar düşüyor? | rastgele − gruplu |
| **RQ3** | Model gerçek direnç biyolojisine mi dayanıyor? | SHAP + ayrışma deneyi |
| **RQ4** | LLM raporu model çıktısına sadık mı? | uydurma oranı, R/S tutarlılığı |

---

## 2. Veri

**Kaynak:** NCBI Pathogen Detection — Isolates Browser
(https://www.ncbi.nlm.nih.gov/pathogens/isolates/)

**Sorgu:** `taxgroup_name:"Klebsiella pneumoniae" AND (AST_phenotypes:meropenem* OR AST_phenotypes:ciprofloxacin*)`

**İndirme tarihi:** 22 Kasım 2026 · Table / Tab-delimited (.tsv) · `AST phenotypes` sütunu elle eklendi

**Ham dosya:** 1608 izolat, 472 SNP kümesi

### Neden bu iki antibiyotik

Zıt direnç mekanizmaları seçildi:

- **Meropenem** — direnç tek bir gene bağlı (karbapenemaz enzimi ilacı parçalar)
- **Siprofloksasin** — direnç birikimli (tek mutasyon yetmez, hedefte iki mutasyon gerekir)

Kuralın ne zaman yettiğini ve ne zaman yetmediğini aynı veride göstermek için.

### Hazırlama kararları

| Karar | Gerekçe | Sonuç |
|---|---|---|
| 2 tekrar eden BioSample silindi | En yeni `Create date` tutuldu | 1606 izolat |
| Sadece `COMPLETE` ve `POINT` gen çağrıları | `PARTIAL`, `HMM`, `MISTRANSLATION` genin varlığını kanıtlamıyor | Tüm çağrıların %94,6'sı |
| En az 10 izolatta geçen genler | Nadir genler gürültü ve aşırı uyum kaynağı | 594 gen → **160 gen** |
| Etiket sadece R ve S | `I`, `SDD`, `ND` belirsiz | — |
| SNP kümesi olmayanlar atılmadı | Her biri kendi grubu sayıldı | **1082 grup** |

### Soy yapısı — bu sayı önemli

| | |
|---|---|
| Toplam izolat | 1606 |
| SNP kümesi olmayan | 610 |
| Toplam grup | 1082 |
| **Veride akrabası olmayan izolat** | **905 (%56)** |
| Akrabası olan izolat | 701 (%44) |
| 2+ üyeli grup | 177 |
| En büyük grup | 30 izolat |

İzolatların yarısından fazlasının veride akrabası yok. Bu, ölçülebilecek
sızıntıyı doğrudan sınırlıyor — Bölüm 5'te buna dönülüyor.

### Etiket dağılımı

| Antibiyotik | İzolat | Dirençli | Duyarlı |
|---|---|---|---|
| Meropenem | 1364 | 727 | 637 |
| Siprofloksasin | 1362 | 960 (%70) | 402 |

Siprofloksasin verisi dengesiz — metrik seçimi bu yüzden kritik (Bölüm 4).

---

## 3. Kural tabanlı baseline

Makine öğrenmesi kullanmadan, sadece bilinen biyolojiyle tahmin. Eğitim yok,
parametre yok, olasılık yok — katalogda arama.

### Meropenem kuralı

Herhangi bir karbapenemaz geni varsa → dirençli.

Karbapenemazlar **aile bazlı** eşleştiriliyor: `blaKPC`, `blaNDM`, `blaIMP`,
`blaVIM`'in numaralı her aleli, artı sınıf D'nin OXA-48 benzeri kolu
(`blaOXA-48`, `-162`, `-181`, `-204`, `-232`, `-244`, `-245`, `-484`, `-519`).

Dışarıda bırakılanlar ve nedeni:

- `blaOXA-1`, `-2`, `-9`, `-10` — dar etkili oksasilinaz, karbapenemleri hidrolize etmiyor
- Numarasız `blaKPC` / `blaOXA` — alel çözümlenememiş, kanıt yetersiz

### Siprofloksasin kuralı

Üç versiyon denendi:

| Kural | Tanım | BalAcc |
|---|---|---|
| Dar | Herhangi bir QRDR mutasyonu | 0,788 |
| Geniş | QRDR **veya** PMQR | 0,785 |
| **Rafine** | **(2+ QRDR) VEYA PMQR** | **0,877** |

`oqxA` / `oqxB` hiçbirine alınmadı — *K. pneumoniae*'de doğal olarak bulunuyorlar,
herkeste olan bir şey ayırt edici olamaz.

### Karışıklık matrisleri

**Meropenem** (n=1364)

| | Lab: R | Lab: S |
|---|---|---|
| Kural: R | 650 | 58 |
| Kural: S | 77 | 579 |

Duyarlılık 0,894 · Özgüllük 0,909 · F1 0,906 · **BalAcc 0,902**

**Siprofloksasin, rafine kural** (n=1362)

| | Lab: R | Lab: S |
|---|---|---|
| Kural: R | 938 | 90 |
| Kural: S | 22 | 312 |

Duyarlılık 0,977 · Özgüllük 0,776 · F1 0,944 · **BalAcc 0,877**

### Neden train/test ayırmadık

Kural hiçbir şey öğrenmiyor. Veriden tahmin edilen tek bir parametre yok,
dolayısıyla aşırı uyum riski de yok. Kural önceden sabit, tüm veride
çalıştırmak doğru olan.

**Dürüstlük notu:** Rafine siprofloksasin kuralı veriye bakıldıktan sonra
yazıldı (QRDR eşiği veride görülüp öyle kurgulandı). Skoru iyimser okunmalı.
Meropenem kuralı ve dar siprofloksasin kuralı tamamen literatürden geliyor.

---

## 4. Modeller ve değerlendirme

### Modeller

**XGBoost** (`XGBClassifier`): 400 ağaç, derinlik 4, öğrenme oranı 0,1,
subsample ve colsample 0,8, `random_state=42`.

**Logistic Regression**: doğrusal karşılaştırma. XGBoost'un kazancının ağaç
yapısından mı veriden mi geldiğini ayırmak için.

**Neden derin öğrenme yok:** 1606 satır, 160 ikili özellik — küçük ve tablo
biçiminde, sıralı veya uzamsal yapı yok. Bu boyutta gradient boosting daha iyi
çalışıyor. Ayrıca lojistik regresyon XGBoost'a 0,003 fark atıyor; doğrusal bir
model neredeyse yetişiyorsa tavan model kapasitesinde değil.

### Girdi ve çıktı

**Modelin girdisi:** tek satır, ikili vektör. Her sütun bir gen, 1 = var, 0 = yok.

| Model | Özellik sayısı | Hangileri |
|---|---|---|
| Meropenem | 160 | Eşiği geçen tüm genler |
| Siprofloksasin | 19 | Sadece nedensel (10 QRDR + 9 PMQR) |

**Modelin çıktısı:** `predict_proba` → 0–1 arası direnç olasılığı. 0,5 eşiğiyle
R/S'ye çevriliyor.

Siprofloksasinde 19 özelliğe düşülmesi bir tercih değil, RQ3'ün sonucu
(Bölüm 6.3).

### İki bölme stratejisi

| | Nasıl | Ne ölçüyor |
|---|---|---|
| `StratifiedKFold` | İzolatlar rastgele dağıtılıyor | Literatürün yaptığı — **sorunlu** |
| `StratifiedGroupKFold` | Bir soy ya tamamen eğitimde ya tamamen testte | Görülmemiş soyda gerçek performans |

İkisi arasındaki fark = **soy sızıntısı**. Projenin teknik omurgası bu tek
parametre farkı (`groups=` SNP kümesi).

### Neden balanced accuracy

Siprofloksasin verisi %70 dirençli. Dengesiz veride F1 yanıltıyor:

- Rafine kuralın F1'i **0,944** — mükemmel görünüyor
- Ama özgüllüğü **0,776** — duyarlı bakterilerin dörtte birine "dirençli" diyor
- **"Hepsine dirençli de" diyen boş bir kural bile F1 0,827 alıyor**

Balanced accuracy = (duyarlılık + özgüllük) / 2. İki sınıfa eşit ağırlık
verdiği için kaçamak yok; o boş kural burada 0,5 alır.

---

## 5. RQ1 + RQ2 — Sonuçlar

### Meropenem (1364 izolat)

| Model | Bölme | F1 | BalAcc |
|---|---|---|---|
| **Kural** | — | **0,906** | **0,902** |
| LogReg | rastgele | 0,901 | 0,900 |
| LogReg | gruplu | 0,894 | 0,891 |
| XGBoost | rastgele | 0,904 | 0,901 |
| XGBoost | gruplu | 0,894 | 0,892 |

**Bulgu: ML kuralın ALTINDA.** Gruplu bölmede XGBoost 0,892, kural 0,902.
Direnç tek gene bağlı olduğunda makine öğrenmesinin ekleyecek bir şeyi yok.

### Siprofloksasin (1362 izolat)

| Model | Bölme | F1 | BalAcc |
|---|---|---|---|
| Kural (dar) | — | 0,843 | 0,788 |
| Kural (geniş) | — | 0,914 | 0,785 |
| Kural (rafine) | — | 0,944 | 0,877 |
| LogReg | rastgele | 0,952 | 0,915 |
| LogReg | gruplu | 0,940 | 0,896 |
| XGBoost | rastgele | 0,954 | 0,920 |
| XGBoost | gruplu | 0,939 | 0,899 |

![Rastgele ve gruplu bölme karşılaştırması](../results/figures/fig2_random_vs_grouped.png)

Meropenem panelinde kesikli kural çizgisi dört modelin de üstünde.
Siprofloksasinde modeller kuralın üstünde ama gruplu bölmede düşüyorlar.

### Sızıntı ne kadar

| Ölçüm | Sızıntı |
|---|---|
| Meropenem, 160 gen | −0,009 |
| Siprofloksasin, 160 gen | −0,021 |

**Beklenenden küçük.** Üç sebebi var ve üçü de ölçülmüş durumda:

1. **İzolatların %56'sının veride akrabası yok.** Onlar için iki bölme yöntemi
   özdeş. Sızıntı ancak %44 üzerinden kendini gösterebiliyor.

2. **Sadece 160 özellik var ve biyolojik olarak hedefli.** Modelin soy
   ezberleyecek alanı dar. Ham genom / k-mer çalışmalarında milyonlarca özellik
   oluyor — sızıntı orada çok daha büyük olmalı.

3. **Bu veride direnç gerçekten gene bağlı.** Özellikle meropenemde ilişki
   neredeyse deterministik.

İkinci maddenin kanıtı Bölüm 6.3'teki ayrışma deneyi.

### İstikrar testi

5 tohum × 5 kat = 25 ölçüm, gruplu bölme, 160 gen:

| | Ortalama | Std | Aralık |
|---|---|---|---|
| Rafine kural | 0,877 | 0,020 | 0,868–0,896 |
| XGBoost | 0,900 | 0,023 | 0,840–0,925 |

Fark +0,023, XGBoost 25 katın 22'sinde önde. Tek bir 5 katlı çalıştırmada fark
güvenilir değildi (bir kat ters dönüyordu) — tekrarlı ölçümle yön tutarlı hale
geldi.

Dikkat: kuralın aralığı 0,028, XGBoost'unki 0,085. **Model soy kompozisyonuna
duyarlı, kural değil.**

---

## 6. RQ3 — Model neye dayanıyor

### 6.1 Mekanizma: eşik, gradyan değil

QRDR mutasyon sayısına göre direnç oranı:

| QRDR | İzolat | Dirençli |
|---|---|---|
| 0 | 510 | %38 |
| 1 | 124 | %32 |
| 2 | 417 | **%99,3** |
| 3 | 311 | **%99,7** |

![QRDR eşiği](../results/figures/fig5_qrdr_threshold.png)

Kademeli artış yok, **keskin bir eşik** var. Bir mutasyondan ikiye geçişte
direnç %32'den %99'a sıçrıyor.

PMQR ile birlikte daha ayrıntılı:

| QRDR | PMQR | İzolat | Dirençli |
|---|---|---|---|
| 0 | yok | 242 | %4 |
| 0 | var | 268 | %70 |
| 1 | yok | 92 | %14 |
| 1 | var | 32 | %84 |
| 2+ | yok | 340 | %100 |
| 2+ | var | 388 | %99 |

Rafine kural doğrudan bu tablodan çıktı. Ve kuralın hataları tam olarak
açıklanıyor:

- Dar kuralın 88 yanlış alarmının **84'ü** tek-mutasyonlu gruptan
- Dar kuralın 196 kaçırdığının **184'ü** PMQR taşıyor
- Geniş kuralın kaçırdığı 12 izolat tam olarak sıfır-mutasyonlu, PMQR'sız dirençliler

### 6.2 SHAP — model neye bakıyor

![SHAP önem sıralaması](../results/figures/fig4_shap_importance.png)

En etkili beş gen (siprofloksasin, ortalama |SHAP|):

| Gen | SHAP | Tür |
|---|---|---|
| `parC_S80I` | 1,82 | QRDR |
| `gyrA_S83I` | 1,08 | QRDR |
| `qnrS1` | 0,70 | PMQR |
| `qnrB1` | 0,67 | PMQR |
| `blaCTX-M-15` | 0,49 | **nedensel değil** |

`parC_S80I`'nin birinci olması mekanizma analizini **bağımsız olarak
doğruluyor.** Kinolon mutasyonları sırayla birikiyor (önce gyrA, sonra parC),
dolayısıyla parC varlığı "çift mutasyonlu" demenin kısa yolu. `parC_S80I` 740
izolatta, 2+ mutasyonlu grup 728 izolat — neredeyse aynı küme.

**Model, bizim gruplayarak bulduğumuz eşik kuralını kendi keşfetmiş.**

Dikkat dağılımı (160 genin tamamı):

| | Pay | Gen başına |
|---|---|---|
| Nedensel genler (19) | %49,5 | %2,6 |
| Diğer genler (141) | %50,5 | %0,36 |

Modelin dikkatinin **yarısı** direnç mekanizmasıyla ilgisi olmayan genlerde.

### 6.3 Ayrışma deneyi — en güçlü sonuç

![Özellik seti deneyi](../results/figures/fig3_feature_sets.png)

| Özellik seti | Rastgele | Gruplu | Sızıntı |
|---|---|---|---|
| Sadece nedensel (19 gen) | 0,921 | **0,912** | **−0,008** |
| Sadece diğer (141 gen) | 0,883 | 0,857 | −0,026 |
| Tüm genler (160) | 0,920 | 0,899 | −0,021 |

Üç bulgu:

1. **141 nedensel olmayan özelliği atmak modeli iyileştiriyor** (0,899 → 0,912).
   Yardım etmiyorlar, görülmemiş soylara genellemeyi bozuyorlar.

2. **Sızıntı neredeyse tamamen onlardan geliyor** (−0,008'e karşı −0,026).
   `gyrA`/`parC` mutasyonları soya değil nedensel biyolojiye bağlı olduğu için
   bölme yöntemi onları etkilemiyor.

3. Nedensel olmayanlar tek başına 0,857 yapıyor — ortak direnç sinyali gerçek
   ve güçlü, ama en çok düşen set de bu.

**Projenin en iyi modeli: 19 nedensel gen + XGBoost + gruplu CV = 0,912.**

**Metodolojik mesaj:** soy sızıntısı modelin değil **özellik setinin** kusuru.
Biyolojik bilgiyle özellik seçimi hem performansı artırıyor hem sızıntıyı
neredeyse sıfırlıyor.

### 6.4 Nedensel / nedensel olmayan ayrımı

**Nedensel gen** = bu ilaca direnci gerçekten yapan gen.
**Nedensel olmayan** = başka bir ilaca karşı gerçek direnç geni; aynı plazmitte
taşındığı için modelde görünüyor.

Siprofloksasin için nedensel sayılan 19 gen:

- 10 QRDR mutasyonu (`gyrA_*`, `parC_*`) — ilacın hedefini değiştiriyor
- 9 PMQR geni (`qnr*`, `aac(6')-Ib-cr5`) — ilacın kendisine saldırıyor

Nedensellik **ilaca göre** değişiyor: `blaKPC-2` meropenem için nedensel,
siprofloksasin için değil.

**Ayrım keyfi mi?** Üç cevap:

1. Etiketleme sonuçlara bakılmadan, literatürden yapıldı
2. Ölçüt mekanizma testi, kanaat değil — herkes kontrol edebilir
3. **Veri bağımsız olarak doğruladı:** keyfi olsaydı iki yarı aynı davranırdı,
   üç kat fark çıkmazdı

---

## 7. Ana sonuç — Ayrıştırma

![Ayrıştırma](../results/figures/fig1_decomposition.png)

Siprofloksasin, balanced accuracy, en iyi model (19 nedensel gen):

| Aşama | Skor | Fark |
|---|---|---|
| 1. Dar kural (naif baseline) | 0,788 | — |
| 2. Rafine kural (biyoloji temelli) | 0,877 | **+0,089** |
| 3. XGBoost, nedensel genler, gruplu | 0,912 | **+0,035** |
| 4. XGBoost, nedensel genler, rastgele | 0,921 | **+0,009** |

Dikkatsiz bir çalışma en alttaki sayıyı alıp en üstteki naif kuralla
karşılaştırır ve **"ML +0,133 kazandırdı"** der. O 0,133'ün dağılımı:

| Kaynak | Pay | Ne anlama geliyor |
|---|---|---|
| **0,089** | **%67** | Kötü tasarlanmış karşılaştırma çizgisi — ML'le ilgisi yok |
| **0,035** | **%26** | ML'in gerçek katkısı |
| **0,009** | **%7** | Soy sızıntısı — ölçüm hatası |

**Üçte ikisi ML'den gelmiyor.**

Tüm 160 genle yapılan versiyonda dağılım farklıydı (ML 0,023 / sızıntı 0,020).
Özellik setini biyolojiye göre budamak, sızıntıdan 0,011 alıp gerçek katkıya
aktarıyor. İki versiyonun karşılaştırması bulgunun kendisi.

---

## 8. RQ4 — LLM rapor sadakati

Tahmin sonuçları bir yerel LLM'e yorumlatılıyor. Soru: üretilen rapor,
kendisine verilen verilerle tutarlı mı?

**Yöntem:** 20 izolat, `llama3.2:3b` (Ollama, yerel), sabit tohum, elle hiçbir
rapor ayıklanmadı. Üretilen metni verilen verilerle karşılaştıran otomatik bir
denetim fonksiyonu yazıldı.

| Kontrol | Sonuç |
|---|---|
| Hatasız üretilen rapor | 20 / 20 |
| **Verilmemiş gen uydurma** | **%0** |
| **"Yok" denen geni var gibi yazma** | **%30** |
| **Model kararına ters cümle (R/S)** | **%15** |
| Güven seviyesini kelimeyle yazma | %90 |
| Disclaimer taşıyan rapor | %90 |
| Rapor başına ortalama gen sayısı | 4,4 |

**Bulgu: LLM uydurmuyor, yokluğu yanlış okuyor.** Bahsettiği her gen prompt'ta
vardı. 6 raporda `present: 0` diye verilen bir gen varmış gibi anlatıldı,
3 raporda direnç kararı ters çevrildi.

Ayrım pratik: uydurma modelin özelliği olurdu ve düzeltmesi zor; yapılandırılmış
olumsuz kanıtı yanlış okumak prompt ve veri formatının özelliği, düzeltilebilir.
Prompt'a açık bir "HOW TO READ THE DATA" bloğu eklemek, raporun kendi güven
seviyesini yazma oranını aynı izolatlarda **%70'ten %90'a** çıkardı.

**Ölçüm sürecinin kendisi de bir bulgu.** İlk versiyonda "uydurma" %45 çıktı.
Bayraklanan genlerin listesine tek tek bakınca hepsinin prompt'a `present: 0`
olarak gönderilen genler olduğu görüldü — ölçüt hatalıydı, model değil. Ölçüt
üçe ayrıldı. Aynı şekilde R/S tutarsızlığı önce %5 görünüyordu; "will be
effective" gibi dolaylı ifadeler kontrole eklenince %15'e çıktı. İkisi de
modelin değil, **ölçüm aracının** düzeltilmesiydi.

---

## 9. Uygulama

### Mimari

```
data.py      rules.py      llm.py        ← hiçbir modüle bağımlı değil
   └─────┬─────┘              │
      models.py               │
         │                    │
     predict.py               │
         └──────────┬─────────┘
          rq4.py  /  streamlit_app.py
```

**`llm.py`'ın hiçbir şeye bağımlı olmaması en savunulabilir tasarım kararı.**
LLM katmanı modele, veriye, kurala erişemiyor. Eline sadece bitmiş bir sözlük
veriliyor. "LLM tahmin yapmıyor" bir söz değil, **mimari bir garanti**.

| Dosya | Satır | İşi |
|---|---|---|
| `data.py` | 81 | Tablo okuma, gen matrisi, etiketler, gruplar |
| `rules.py` | 111 | Katalog kuralları, saf fonksiyonlar |
| `models.py` | 66 | XGBoost eğitimi ve kaydı |
| `predict.py` | 141 | Tek izolat: kural + model + SHAP + güven |
| `llm.py` | 199 | Rapor üretimi ve denetimi |
| `rq4.py` | 73 | Toplu sadakat ölçümü |
| `figures.py` | 286 | Görsel üretimi |

Toplam 1484 satır Python, 527'si test.

### Girdi / çıktı

**Girdi, iki yoldan:**

1. Veri setinden izolat seçimi
2. AMRFinderPlus veya MicroBIGG-E `.tsv` yüklemesi

İkisi de **gen adları kümesine** dönüşüp `predict_isolate(gene_set)`'e gidiyor.

**Çıktı:** tek bir sözleşme sözlüğü — kural kararı + gerekçesi, model kararı +
olasılığı, uyuşma durumu, SHAP ilk 5, güven seviyesi. Üç tüketici (arayüz, LLM,
RQ4) aynı şekli okuyor.

### Savunulacak tasarım kararları

| Karar | Neden |
|---|---|
| Gen listesi modelle aynı `.joblib` dosyasında | Tahmin anında sütun sırası garanti altında |
| Kurallar tam gen kümeleri üstünde ölçülüyor | Kural biyoloji sorgusu, modelleme filtresine tabi değil |
| Değerlendirme ve arayüz aynı `explain_*` fonksiyonunu çağırıyor | İki ayrı yol zamanla birbirinden kopar |
| Her kural `(karar, gerekçe)` döndürüyor | Açıklama bedava geliyor |
| Üç LLM arka ucu (`template` / `ollama` / `anthropic`) | `template` modelsiz çalışıyor — demo hiç patlamaz |

### Güven kontrolü

Yeni bir izolat geldiğinde eğitim verisindeki 1606 izolatla Jaccard benzerliği
hesaplanıyor. Eşik 0,70; 10+ benzer izolat varsa "high", 3+ varsa "medium",
yoksa "low". Model tanımadığı bir soyla karşılaştığında kullanıcı uyarılıyor.

### Teknoloji yığını

| Katman | Teknoloji |
|---|---|
| Dil | Python 3.14.8, venv |
| Veri | pandas 3.1.1, numpy 2.5.5 |
| Model | xgboost 3.4.1, scikit-learn 1.9.1 |
| Açıklama | shap 0.54.1 (`TreeExplainer`) |
| Kalıcılık | joblib 1.6.0 |
| Arayüz | streamlit 1.67.0 |
| Görsel | matplotlib 3.11.2 |
| LLM | Ollama + `llama3.2:3b`, `urllib` (standart kütüphane) |
| Test | pytest 9.2.0 — 45 test |

---

## 10. Bulunan iki hata

Projenin kendi eleştirdiği hatayı kendi kodunda bulması, raporun en güçlü
bölümlerinden biri.

### 10.1 Karbapenemaz listesi eksikti

Kural, veri setinde en az 10 izolatta geçen genlerden türetilmiş 8 alellik sabit
bir liste kullanıyordu. Ama **bir kural model değildir** — özellik setinin
frekans filtresine tabi olmasının hiçbir gerekçesi yok.

Listenin kaçırdığı 18 karbapenemaz geni vardı: `blaOXA-204` (9 izolat),
`blaVIM-1` (6), `blaNDM-4` (6), `blaKPC-4` (5) ve 14 tanesi daha.

**Düzeltme:** sabit alel listesi yerine aile bazlı eşleşme; ve kurallar artık
160 genlik matris yerine **tam gen kümeleri** üstünde ölçülüyor.

**Etki:** meropenem kuralı 0,897/0,896 → **0,906/0,902**. ML zaten kuralın
altındaydı, şimdi daha da altında — **RQ1'in sonucu güçlendi**.

Regresyon testi eklendi (`test_meropenem_rule_accepts_an_uncommon_allele`).

### 10.2 MicroBIGG-E dosyası yanlış okunuyordu

Uygulamanın `.tsv` yükleme yolu hiç test edilmemişti. Gerçek bir MicroBIGG-E
indirmesi denendiğinde: dosyadaki 54 satırdan **53 gen** okundu, oysa doğrusu
**29**. MicroBIGG-E antibiyotik direnç genlerinin yanında stres yanıtı (bakır,
gümüş, arsenik) ve virülans genlerini de listeliyor.

**Düzeltme:** `Type` sütunu varsa sadece `AMR` satırları alınıyor; sütun adları
normalize edilerek AMRFinderPlus, MicroBIGG-E ve BigQuery yazımlarının hepsi
tanınıyor.

10 test eklendi (`tests/test_predict.py`).

---

## 11. Sınırlamalar

**Veri ve ölçüm**

- İzolatların %56'sının veride akrabası yok; ölçülebilir sızıntı bu yüzden seyreltilmiş
- SNP kümesi soy için bir vekil; mükemmel bir soy tanımı değil
- Rafine siprofloksasin kuralı veriye bakıldıktan sonra yazıldı, skoru iyimser
- Tüm değerlendirme çapraz doğrulamayla; ayrı bir nihai test seti tutulmadı

**Model**

- Girdi sadece gen var/yok. Kopya sayısı, ifade düzeyi, katalog dışı mutasyonlar görünmüyor
- Porin bozulması 120 ayrı varyanta dağılmış; 108'i eşiği geçemiyor, porin taşıyan izolatların **%20'si modele görünmez**
- Model meropenemde `blaNDM-1` yerine yanındaki `ble` genine beş kat fazla ağırlık veriyor (`ble` 236 izolatta, 235'inde `blaNDM` de var — %99,6). Doğru cevap, vekil gerekçe
- Hiperparametre araması yapılmadı; parametreler baştan sabitlendi ve tüm karşılaştırmalarda aynı tutuldu

**LLM katmanı**

- n=20, tek yerel model — oranlar gösterge niteliğinde
- Sadakat kontrolü sezgisel: gen adlarını ve küçük bir ifade kümesini arıyor; dolaylı anlatımı kaçırabilir, akıl yürütmeyi değil yalnızca ifade edilen olguları doğrular

**Kapsam**

- AMRFinderPlus çalıştırılmıyor, çıktısı tüketiliyor (Bioconda paketi yalnızca Linux/macOS)
- İki antibiyotik, tek tür
- **Araştırma aracı. Klinik karar için kullanılamaz.**

---

## 12. Devam projesi

Ham genomdan tahmin: pan-genom (Bakta/Prokka + Panaroo, ~10–20 bin gen sütunu)
veya k-mer tabanlı. Veri kaynağı hazır — `Assembly` sütununda 1334 izolat için
GCA numarası var.

**Soru:** katalogdan çıkınca gerçek yeni sinyal mi geliyor, yoksa daha fazla soy
ezberi mi?

**Hipotez, bu projeden çıkıyor:** RQ3 sızıntının nedensel olmayan özelliklerden
geldiğini gösterdi. Milyonlarca nedensel olmayan özellikle çalışıldığında
sızıntının çok daha büyük olması bekleniyor.

**İkinci hipotez:** alel düzeyindeki özellikleri mekanizma düzeyinde toplamak
(tek bir "porin bozuk" özelliği, tek bir "NDM ailesi" özelliği) hem sızıntıyı
azaltır hem performansı artırır.

---

## 13. Sayı özeti

| | |
|---|---|
| İzolat | 1606 (1608 → 2 tekrar silindi) |
| Gen özelliği | 160 (594'ten, ≥10 izolat eşiğiyle) |
| Soy grubu | 1082 · %56'sı tek başına |
| Meropenem | 1364 izolat · 727 R / 637 S |
| Siprofloksasin | 1362 izolat · 960 R / 402 S |
| **Meropenem kuralı** | **0,906 F1 / 0,902 BalAcc** |
| Meropenem XGBoost (gruplu) | 0,894 / 0,892 — **kuralın altında** |
| **Siprofloksasin rafine kural** | **0,944 / 0,877** |
| Siprofloksasin XGBoost (gruplu, 160 gen) | 0,939 / 0,899 |
| **En iyi model (19 nedensel gen, gruplu)** | **0,912 BalAcc** |
| Sızıntı: tüm genler | −0,021 |
| Sızıntı: nedensel genler | −0,008 |
| Sızıntı: nedensel olmayan genler | −0,026 |
| **Ayrıştırma** | **%67 baseline · %26 ML · %7 sızıntı** |
| SHAP dikkat dağılımı | %49,5 nedensel / %50,5 diğer |
| RQ4 gen uydurma | %0 |
| RQ4 yokluğu yanlış okuma | %30 |
| RQ4 R/S ters çevirme | %15 |
| Kod | 1484 satır Python · 45 test |

---

## 14. Bir dakikalık özet

> Literatürde genomdan antibiyotik direnci tahmin eden çalışmalar yüksek skorlar
> bildiriyor; ben bu skorların ne kadarının gerçek olduğunu ölçtüm.
>
> İki sorun var. Bakteriler klonal çoğaldığı için veri tabanları aynı soydan
> yüzlerce izolat içeriyor — rastgele böldüğünde model direnci değil soyu
> ezberliyor. İkincisi, çalışmalar genelde zayıf bir karşılaştırma çizgisi
> kullanıyor.
>
> *Klebsiella pneumoniae*'de 1606 izolatla iki antibiyotik üzerinde ölçtüm.
> Siprofloksasinde naif baseline ile ML arasındaki 0,133'lük farkın %67'si kötü
> baseline'dan, %26'sı gerçek ML katkısından, %7'si soy sızıntısından geliyor.
> Meropenemde ise ML, düzgün yazılmış kuralın altında kalıyor.
>
> En güçlü bulgu: nedensel olmayan 141 geni atmak modeli hem iyileştiriyor hem
> sızıntıyı neredeyse sıfırlıyor. Yani soy sızıntısı modelin değil özellik
> setinin kusuru.
>
> İkinci aşamada tahminleri yerel bir LLM'e yorumlattım ve raporların
> doğruluğunu otomatik denetledim. LLM gen uydurmuyor ama %15 oranında direnç
> kararını ters yazıyor — yorumlama katmanı denetimsiz kullanılamaz.
