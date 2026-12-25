# Beyond the Resistance Catalog

**Klebsiella pneumoniae'de genomdan antibiyotik direnci tahmini: soy sızıntısının
ve kural tabanlı karşılaştırmanın ayrıştırılması**

Mehmet Açıkgöz · Adana Alparslan Türkeş Bilim ve Teknoloji Üniversitesi
Yazılım Mühendisliği Bölümü · Aralık 2026

Kod ve veri: `github.com/mehmetacgz458/beyond-the-resistance-catalog`

---

## Özet

Genom dizisinden antibiyotik direnci tahmin eden makine öğrenmesi çalışmaları
yüksek başarı oranları bildirmektedir. Bu çalışma, bildirilen başarının ne
kadarının gerçek bir modelleme katkısından, ne kadarının metodolojik
seçimlerden kaynaklandığını ölçmektedir.

İki ayrı etki incelenmiştir. Birincisi **soy sızıntısı**: bakteriler klonal
çoğaldığı için veri tabanları aynı soydan çok sayıda izolat içerir ve rastgele
bölme yapıldığında model direnç mekanizması yerine soy kimliğini öğrenebilir.
İkincisi **karşılaştırma çizgisinin tasarımı**: bilinen direnç genlerine
dayanan kural tabanlı bir yaklaşımın ne kadar başarılı olduğu çoğu çalışmada
ölçülmemektedir.

NCBI Pathogen Detection veri tabanından alınan 1606 *K. pneumoniae* izolatı ile
meropenem ve siprofloksasin üzerinde çalışılmıştır. Siprofloksasinde, naif bir
karşılaştırma çizgisi ile en iyi modelin rastgele bölmedeki skoru arasındaki
0,133 birimlik farkın %67'si karşılaştırma çizgisinin tasarımından, %26'sı
makine öğrenmesinin gerçek katkısından, %7'si soy sızıntısından kaynaklanmaktadır.
Meropenemde ise model, doğru kurulmuş kural tabanlı yaklaşımın altında
kalmaktadır.

Ayrıca soy sızıntısının modelin değil **özellik setinin** bir özelliği olduğu
gösterilmiştir: nedensel olmayan 141 gen çıkarıldığında model hem iyileşmekte
(0,899 → 0,912) hem sızıntı neredeyse ortadan kalkmaktadır (−0,021 → −0,008).

Çalışmanın ikinci aşamasında tahmin çıktıları yerel bir dil modeline
yorumlatılmış ve üretilen raporların veriye sadakati otomatik olarak
ölçülmüştür. Dil modeli veri setinde bulunmayan gen üretmemiş (%0), ancak
yapılandırılmış "yok" bilgisini %30 oranında yanlış okumuş ve %15 oranında
direnç kararını ters bildirmiştir.

**Anahtar kelimeler:** antimikrobiyal direnç, soy sızıntısı, veri sızıntısı,
gradient boosting, açıklanabilir yapay zekâ, SHAP, büyük dil modelleri

---

## 1. Giriş

### 1.1 Problem

Antimikrobiyal direnç, dünya genelinde artan bir halk sağlığı sorunudur. Genom
dizilemenin ucuzlaması, bir bakterinin hangi antibiyotiklere dirençli olduğunu
genomundan tahmin etme fikrini gündeme getirmiş ve bu alanda çok sayıda makine
öğrenmesi çalışması yayımlanmıştır. Bildirilen başarı oranları genellikle
yüksektir.

Ancak bu alanda iki metodolojik sorun yeterince ele alınmamaktadır.

**Soy sızıntısı.** Bakteriler eşeysiz çoğalır; yavru hücre ebeveyniyle
neredeyse aynı genoma sahiptir. Kamuya açık izolat veri tabanları, özellikle
salgın takibi kapsamında toplandıkları için, aynı soydan yüzlerce izolat
içerebilir. Veri rastgele eğitim ve test kümelerine bölündüğünde, bir
izolatın yakın akrabasının eğitim kümesinde kalması olasıdır. Model bu durumda
direnç mekanizmasını değil soy kimliğini öğrenerek yüksek skor üretebilir;
ancak daha önce görmediği bir soyla karşılaştığında başarısı düşer.

**Karşılaştırma çizgisinin zayıflığı.** Direnç genleri uzun süredir
kataloglanmaktadır ve bilinen bir direnç genine bakmak tek başına güçlü bir
tahmin yöntemidir. Makine öğrenmesinin katkısı, ancak düzgün kurulmuş böyle bir
kural ile karşılaştırıldığında anlamlıdır. Literatürdeki çalışmaların önemli bir
kısmı bu karşılaştırmayı yapmamakta veya zayıf bir kural kullanmaktadır.

### 1.2 Amaç ve araştırma soruları

Bu çalışma, bildirilen performans farkını ölçülebilir bileşenlerine ayırmayı
amaçlamaktadır.

| | Araştırma sorusu | Ölçüt |
|---|---|---|
| **RQ1** | Makine öğrenmesi, bilinen gen kuralını ne kadar geçmektedir? | Δ F1, Δ balanced accuracy |
| **RQ2** | Soya göre gruplu bölmede başarı ne kadar düşmektedir? | rastgele − gruplu |
| **RQ3** | Model gerçek direnç biyolojisine mi dayanmaktadır? | SHAP, ayrışma deneyi |
| **RQ4** | Dil modeli raporu model çıktısına sadık mıdır? | uydurma oranı, karar tutarlılığı |

---

## 2. Materyal ve yöntem

### 2.1 Veri kaynağı

Veriler NCBI Pathogen Detection Isolates Browser üzerinden 22 Kasım 2026
tarihinde indirilmiştir.

**Sorgu:**
`taxgroup_name:"Klebsiella pneumoniae" AND (AST_phenotypes:meropenem* OR AST_phenotypes:ciprofloxacin*)`

İndirme biçimi tab ile ayrılmış tablo; `AST phenotypes` sütunu sütun seçimiyle
eklenmiştir. Ham dosya 1608 izolat ve 472 SNP kümesi içermektedir.

Veri tabanındaki gen çağrıları NCBI tarafından AMRFinderPlus ile üretilmiştir;
bu çalışmada AMRFinderPlus doğrudan çalıştırılmamış, yayımlanmış çıktıları
kullanılmıştır.

### 2.2 Antibiyotik seçimi

İki antibiyotik, zıt direnç mekanizmalarına sahip oldukları için seçilmiştir:

- **Meropenem** (karbapenem): direnç büyük ölçüde tek bir gene bağlıdır;
  karbapenemaz enzimi ilacı hidrolize eder.
- **Siprofloksasin** (florokinolon): direnç birikimlidir; hedef enzimlerdeki
  tek bir nokta mutasyonu genellikle klinik eşiği geçmez.

Bu seçim, kural tabanlı yaklaşımın ne zaman yeterli olduğunu ve ne zaman
yetersiz kaldığını aynı veri kümesinde göstermeye olanak tanımaktadır.

### 2.3 Veri hazırlama

| Karar | Gerekçe | Sonuç |
|---|---|---|
| Tekrar eden BioSample kayıtları silindi | En güncel kayıt tutuldu | 1606 izolat |
| Yalnızca `COMPLETE` ve `POINT` gen çağrıları alındı | Kısmi çağrılar genin varlığını kanıtlamaz | Tüm çağrıların %94,6'sı |
| En az 10 izolatta görülen genler alındı | Nadir genler gürültü ve aşırı uyum kaynağıdır | 594 → **160 gen** |
| Yalnızca R ve S etiketleri kullanıldı | `I`, `SDD`, `ND` belirsizdir | — |
| SNP kümesi bulunmayan izolatlar çıkarılmadı | Her biri tek üyeli grup sayıldı | **1082 grup** |

Özellik matrisi 1606 × 160 boyutunda ikili (var/yok) bir matristir.

### 2.4 Soy yapısı

Soy göstergesi olarak NCBI'nin SNP kümesi ataması kullanılmıştır.

| | |
|---|---|
| Toplam izolat | 1606 |
| SNP kümesi atanmamış izolat | 610 |
| Toplam grup | 1082 |
| Veri kümesinde akrabası bulunmayan izolat | **905 (%56)** |
| Akrabası bulunan izolat | 701 (%44) |
| İki veya daha fazla üyeli grup | 177 |
| En büyük grup | 30 izolat |

İzolatların yarısından fazlasının veri kümesinde akrabası bulunmamaktadır. Bu
yapı, ölçülebilecek sızıntı miktarını doğrudan sınırlamaktadır (Bölüm 3.3).

### 2.5 Etiket dağılımı

| Antibiyotik | İzolat | Dirençli | Duyarlı |
|---|---|---|---|
| Meropenem | 1364 | 727 | 637 |
| Siprofloksasin | 1362 | 960 (%70) | 402 |

### 2.6 Kural tabanlı karşılaştırma çizgisi

Kural tabanlı yaklaşım, bilinen direnç genlerinin varlığına bakarak karar verir;
veriden öğrenilen hiçbir parametre içermez.

**Meropenem.** Herhangi bir karbapenemaz geni bulunuyorsa dirençli. Karbapenemazlar
aile düzeyinde eşleştirilmiştir: `blaKPC`, `blaNDM`, `blaIMP`, `blaVIM`
ailelerinin numaralı tüm alelleri ile sınıf D'nin OXA-48 benzeri kolu
(`blaOXA-48`, `-162`, `-181`, `-204`, `-232`, `-244`, `-245`, `-484`, `-519`).

`blaOXA-1`, `-2`, `-9` ve `-10` dar etkili oksasilinazlar oldukları için,
alel numarası çözümlenememiş `blaKPC` ve `blaOXA` çağrıları ise kanıt yetersizliği
nedeniyle kapsam dışı bırakılmıştır.

**Siprofloksasin.** Üç kural değerlendirilmiştir:

| Kural | Tanım |
|---|---|
| Dar (naif) | Herhangi bir QRDR mutasyonu |
| Geniş | QRDR mutasyonu veya PMQR geni |
| Rafine | İki veya daha fazla QRDR mutasyonu, ya da PMQR geni |

*K. pneumoniae*'de doğal olarak bulunan `oqxA` ve `oqxB` efluks genleri ayırt
edici olmadıkları için hiçbir kurala dâhil edilmemiştir.

Kurallar, modelin özellik matrisi üzerinde değil izolatların tam gen kümeleri
üzerinde değerlendirilmiştir; frekans filtresi bir modelleme kararıdır ve
biyolojik bir sorguya uygulanması için gerekçe yoktur.

### 2.7 Modeller

**XGBoost** (`XGBClassifier`): 400 ağaç, maksimum derinlik 4, öğrenme oranı 0,1,
`subsample` ve `colsample_bytree` 0,8, sabit tohum. **Lojistik regresyon** ikinci
model olarak, kazancın ağaç yapısından mı veriden mi kaynaklandığını ayırmak
üzere kullanılmıştır.

Derin öğrenme yöntemleri değerlendirilmemiştir: veri 1606 satır ve 160 ikili
özellikten oluşmaktadır, sıralı veya uzamsal bir yapı içermemektedir ve bu
boyutta gradient boosting yöntemleri daha uygundur. Nitekim lojistik regresyon
ile XGBoost arasındaki fark 0,003 birimdir; bu, performans sınırının model
kapasitesinden kaynaklanmadığını göstermektedir.

Hiperparametre araması yapılmamış, parametreler önceden sabitlenerek tüm
karşılaştırmalarda aynı tutulmuştur.

### 2.8 Değerlendirme

İki bölme stratejisi karşılaştırılmıştır:

| Strateji | Davranış |
|---|---|
| `StratifiedKFold` | İzolatlar rastgele dağıtılır |
| `StratifiedGroupKFold` | Bir soy bütünüyle ya eğitimde ya testte bulunur |

İkisi arasındaki fark soy sızıntısı olarak tanımlanmıştır.

Temel ölçüt olarak **balanced accuracy** kullanılmıştır. Siprofloksasin verisi
%70 dirençli olduğundan F1 yanıltıcıdır: tüm izolatlara "dirençli" diyen boş bir
kural bile F1 0,827 almaktadır. Balanced accuracy iki sınıfa eşit ağırlık
verdiğinden bu tür kaçamaklara kapalıdır.

### 2.9 Yazılım

Çalışma Python 3.14 ile gerçekleştirilmiştir. Kullanılan başlıca kütüphaneler:
pandas 3.1.1, numpy 2.5.5, scikit-learn 1.9.1, xgboost 3.4.1, shap 0.54.1,
matplotlib 3.11.2, streamlit 1.67.0, joblib 1.6.0, pytest 9.2.0.

Kod tabanı 1484 satırdır ve 45 birim testi içermektedir. Tüm kod, sonuç
dosyaları ve görseller açık kaynak olarak yayımlanmıştır.

---

## 3. Bulgular — RQ1 ve RQ2

### 3.1 Meropenem

| Model | Bölme | F1 | Balanced accuracy |
|---|---|---|---|
| **Kural** | — | **0,906** | **0,902** |
| Lojistik regresyon | rastgele | 0,901 | 0,900 |
| Lojistik regresyon | gruplu | 0,894 | 0,891 |
| XGBoost | rastgele | 0,904 | 0,901 |
| XGBoost | gruplu | 0,894 | 0,892 |

Soya göre gruplu bölmede her iki model de kural tabanlı yaklaşımın altında
kalmaktadır. Meropenem direnci bu veri kümesinde büyük ölçüde tek bir genin
varlığıyla açıklandığından, makine öğrenmesinin ekleyebileceği bir bilgi
kalmamaktadır.

### 3.2 Siprofloksasin

| Model | Bölme | F1 | Balanced accuracy |
|---|---|---|---|
| Kural (dar) | — | 0,843 | 0,788 |
| Kural (geniş) | — | 0,914 | 0,785 |
| Kural (rafine) | — | 0,944 | 0,877 |
| Lojistik regresyon | rastgele | 0,952 | 0,915 |
| Lojistik regresyon | gruplu | 0,940 | 0,896 |
| XGBoost | rastgele | 0,954 | 0,920 |
| XGBoost | gruplu | 0,939 | 0,899 |

![Rastgele ve gruplu bölme karşılaştırması](../results/figures/fig2_random_vs_grouped.png)

### 3.3 Sızıntı miktarı ve veri yapısının etkisi

| Ölçüm | Sızıntı |
|---|---|
| Meropenem, 160 gen | −0,009 |
| Siprofloksasin, 160 gen | −0,021 |

Ölçülen sızıntı, literatürdeki beklentinin altındadır. Bunun başlıca nedeni veri
kümesinin soy yapısıdır: izolatların %56'sının veri kümesinde akrabası
bulunmamaktadır ve bu izolatlar için iki bölme stratejisi özdeş davranmaktadır.

Bu açıklamayı doğrulamak amacıyla analiz, yalnızca en az bir akrabası bulunan
izolatlarla tekrarlanmıştır (üç tohumun ortalaması, 160 gen, siprofloksasin):

| Veri kümesi | n | Grup | Rastgele | Gruplu | **Sızıntı** |
|---|---|---|---|---|---|
| Tüm izolatlar | 1362 | 896 | 0,921 | 0,898 | **−0,023** |
| Yalnızca akrabası bulunanlar | 634 | 168 | 0,942 | 0,802 | **−0,140** |

Soy yapısının yoğun olduğu alt kümede sızıntı altı kat artmaktadır. Bu sonuç
mekanizmanın gerçekliğini doğrulamakta, ana analizdeki düşük değerin ise bir
seyrelme etkisi olduğunu göstermektedir.

Ana analizin tüm veri kümesi üzerinde yürütülmesi bilinçli bir tercihtir.
Araştırma sorusu, kamuya açık veri tabanlarıyla çalışan yayınların bildirdiği
başarının ne ölçüde şişkin olduğudur; bu yayınlar veri tabanını olduğu gibi
kullanmaktadır. Ayrıca alt kümede rastgele bölme skorunun da yükselmesi
(0,921 → 0,942), bu alt kümenin daha klonal ve temsili olmayan bir yapıda
olduğunu göstermektedir.

### 3.4 Kararlılık

Beş tohum ve beş katlı çapraz doğrulama ile toplam 25 ölçüm (gruplu bölme,
160 gen):

| | Ortalama | Standart sapma | Aralık |
|---|---|---|---|
| Rafine kural | 0,877 | 0,020 | 0,868–0,896 |
| XGBoost | 0,900 | 0,023 | 0,840–0,925 |

Fark +0,023 birimdir ve XGBoost 25 katın 22'sinde öndedir. Tek bir beş katlı
çalıştırmada farkın yönü kararlı değildir. Kuralın değer aralığı 0,028, modelin
0,085'tir; model test kümesinin soy bileşimine kuraldan belirgin biçimde daha
duyarlıdır.

---

## 4. Bulgular — RQ3

### 4.1 Direnç mekanizmasının eşik yapısı

| QRDR mutasyon sayısı | İzolat | Dirençli |
|---|---|---|
| 0 | 510 | %38 |
| 1 | 124 | %32 |
| 2 | 417 | %99,3 |
| 3 | 311 | %99,7 |

![QRDR eşiği](../results/figures/fig5_qrdr_threshold.png)

Direnç oranı mutasyon sayısıyla kademeli olarak artmamakta, birden ikiye geçişte
keskin bir eşik göstermektedir. PMQR genlerinin etkisi hesaba katıldığında:

| QRDR | PMQR | İzolat | Dirençli |
|---|---|---|---|
| 0 | yok | 242 | %4 |
| 0 | var | 268 | %70 |
| 1 | yok | 92 | %14 |
| 1 | var | 32 | %84 |
| 2+ | yok | 340 | %100 |
| 2+ | var | 388 | %99 |

Rafine kural bu dağılımdan türetilmiştir. Kuralların hata profilleri de aynı
tabloyla açıklanmaktadır: dar kuralın 88 yanlış pozitifinin 84'ü tek mutasyonlu
gruptan, 196 yanlış negatifinin 184'ü PMQR taşıyan izolatlardan kaynaklanmaktadır.

Bu kuralın veri incelendikten sonra tasarlandığı, dolayısıyla skorunun iyimser
okunması gerektiği belirtilmelidir. Dayandığı biyolojik ilişkiler literatürde
bilinmektedir; bu veri kümesinde doğrulanmıştır.

### 4.2 SHAP analizi

![SHAP önem sıralaması](../results/figures/fig4_shap_importance.png)

Siprofloksasin modeli için ortalama mutlak SHAP değerine göre en etkili beş
özellik:

| Gen | Ortalama abs SHAP | Sınıf |
|---|---|---|
| `parC_S80I` | 1,82 | QRDR |
| `gyrA_S83I` | 1,08 | QRDR |
| `qnrS1` | 0,70 | PMQR |
| `qnrB1` | 0,67 | PMQR |
| `blaCTX-M-15` | 0,49 | nedensel değil |

`parC_S80I`'nin ilk sırada yer alması mekanizma analizini bağımsız olarak
desteklemektedir. Kinolon direnci mutasyonları sıralı biçimde birikir; `parC`
mutasyonunun varlığı pratikte iki veya daha fazla mutasyon taşıyan izolatları
işaret eder. `parC_S80I` 740 izolatta, iki ve üzeri mutasyonlu grup ise 728
izolatta görülmektedir.

Modelin dikkat dağılımı:

| | Toplam pay | Gen başına |
|---|---|---|
| Nedensel genler (19) | %49,5 | %2,6 |
| Diğer genler (141) | %50,5 | %0,36 |

Modelin dikkatinin yaklaşık yarısı, siprofloksasin direnciyle bilinen bir
mekanizma ilişkisi bulunmayan genler üzerindedir. Bu genler başka ilaç
sınıflarına karşı gerçek direnç genleridir ve aynı plazmit ve integronlarda
birlikte taşındıkları için istatistiksel sinyal üretmektedirler.

### 4.3 Nedensellik tanımı

Bu çalışmada bir gen, ilgili antibiyotiğe karşı direnci açıklayan bilinen bir
mekanizmaya sahipse **nedensel** olarak sınıflandırılmıştır. Nedensellik ilaca
göre değişmektedir; örneğin `blaKPC-2` meropenem için nedensel, siprofloksasin
için değildir.

Siprofloksasin için nedensel kabul edilen 19 gen, 10 QRDR nokta mutasyonu
(`gyrA_*`, `parC_*`) ve 9 PMQR geninden (`qnr*`, `aac(6')-Ib-cr5`) oluşmaktadır.

Sınıflandırma, sonuçlar incelenmeden önce literatüre dayanarak yapılmıştır.
Geçerliliği Bölüm 4.4'teki deneyle bağımsız olarak sınanmıştır.

### 4.4 Ayrışma deneyi

![Özellik seti deneyi](../results/figures/fig3_feature_sets.png)

| Özellik seti | Rastgele | Gruplu | Sızıntı |
|---|---|---|---|
| Yalnızca nedensel (19 gen) | 0,921 | **0,912** | **−0,008** |
| Yalnızca nedensel olmayan (141 gen) | 0,883 | 0,857 | −0,026 |
| Tüm genler (160) | 0,920 | 0,899 | −0,021 |

Üç bulgu elde edilmiştir:

1. Nedensel olmayan 141 özelliğin çıkarılması modeli iyileştirmektedir
   (0,899 → 0,912). Bu özellikler katkı sağlamamakta, görülmemiş soylara
   genellemeyi bozmaktadır.
2. Sızıntı neredeyse tümüyle nedensel olmayan özelliklerden kaynaklanmaktadır
   (−0,008'e karşı −0,026). QRDR mutasyonları soy kimliğine değil nedensel
   biyolojiye bağlı olduğundan bölme stratejisinden etkilenmemektedir.
3. Nedensel olmayan özellikler tek başlarına 0,857 balanced accuracy
   üretmektedir; ortak direnç sinyali gerçek ve güçlüdür, ancak en çok düşüş
   gösteren set de budur.

Bu sonuç, nedensellik sınıflandırmasının keyfi olmadığını da göstermektedir:
sınıflandırma rastgele yapılmış olsaydı iki alt kümenin sızıntı davranışı
arasında üç kat fark beklenmezdi.

**Çalışmanın en iyi modeli: 19 nedensel gen, XGBoost, soya göre gruplu
değerlendirme — 0,912 balanced accuracy.**

---

## 5. Ana bulgu: görünen ML avantajının ayrıştırılması

![Ayrıştırma](../results/figures/fig1_decomposition.png)

Siprofloksasin, balanced accuracy, 19 nedensel genle eğitilmiş model:

| Aşama | Skor | Fark |
|---|---|---|
| 1. Dar kural (naif karşılaştırma çizgisi) | 0,788 | — |
| 2. Rafine kural (biyoloji temelli) | 0,877 | +0,089 |
| 3. XGBoost, soya göre gruplu | 0,912 | +0,035 |
| 4. XGBoost, rastgele bölme | 0,921 | +0,009 |

Naif karşılaştırma çizgisi ile rastgele bölmedeki model skoru arasındaki fark
0,133 birimdir. Bu farkın bileşenleri:

| Bileşen | Pay | Kaynak |
|---|---|---|
| 0,089 | **%67** | Karşılaştırma çizgisinin tasarımı |
| 0,035 | **%26** | Makine öğrenmesinin gerçek katkısı |
| 0,009 | **%7** | Soy sızıntısı |

Farkın üçte ikisi makine öğrenmesinden kaynaklanmamaktadır. Aynı biyolojik
bilginin daha dikkatli kullanılması, herhangi bir model eğitilmeden 0,089
birimlik kazanç sağlamaktadır.

Tüm 160 genle yapılan ayrıştırmada dağılım farklıdır (ML 0,023, sızıntı 0,020).
Özellik setinin biyolojik bilgiyle daraltılması, sızıntıdan 0,011 birim alarak
gerçek katkıya aktarmaktadır.

---

## 6. Bulgular — RQ4: dil modeli raporunun sadakati

Uygulama, tahmin çıktısını okunabilir bir rapora dönüştürmek için yerel bir dil
modeli kullanmaktadır. Dil modeli tahmin üretmemekte, yalnızca hesaplanmış
sonuçları metne çevirmektedir.

Üretilen raporların veriye sadakati otomatik bir denetim fonksiyonuyla
ölçülmüştür. Ölçüm 20 izolat üzerinde, `llama3.2:3b` modeliyle, sabit tohumla
ve elle ayıklama yapılmadan yürütülmüştür.

| Ölçüt | Sonuç |
|---|---|
| Hatasız üretilen rapor | 20 / 20 |
| Veride bulunmayan genden söz eden rapor | **%0** |
| Yok olarak verilen geni var gibi bildiren rapor | **%30** |
| Model kararıyla çelişen ifade içeren rapor | **%15** |
| Güven seviyesini açıkça belirten rapor | %90 |
| Araştırma amaçlı kullanım uyarısı taşıyan rapor | %90 |
| Rapor başına ortalama gen sayısı | 4,4 |

Dil modeli veri setinde bulunmayan gen üretmemiştir; bahsettiği tüm genler
girdide mevcuttur. Hata, yapılandırılmış olumsuz bilginin okunmasında
yoğunlaşmaktadır: 20 raporun 6'sında `present: 0` olarak verilen bir gen var
gibi aktarılmış, 3'ünde direnç kararı ters bildirilmiştir.

Bu ayrım pratik sonuç doğurmaktadır. Bilgi uydurma modelin kendisine ait bir
özellik olup düzeltilmesi güçtür; olumsuz bilginin yanlış okunması ise istem
tasarımına ve veri biçimine bağlıdır. İsteme açık bir okuma talimatı bloğu
eklenmesi, raporun güven seviyesini belirtme oranını aynı izolatlarda %70'ten
%90'a yükseltmiştir.

Ölçüm sürecinin kendisi de bir bulgu üretmiştir. İlk denetim fonksiyonu %45
oranında "uydurma" bildirmiştir; işaretlenen genler incelendiğinde tümünün
isteme `present: 0` olarak gönderilen genler olduğu, dolayısıyla ölçütün hatalı
olduğu görülmüştür. Ölçüt üç ayrı kategoriye bölünerek düzeltilmiştir. Benzer
biçimde karar tutarsızlığı ilk ölçümde %5 görünmüş, dolaylı ifadeler denetime
eklendiğinde %15'e yükselmiştir.

---

## 7. Uygulama

Çalışmanın çıktıları, tek bir izolat için tahmin üreten bir web arayüzünde
toplanmıştır.

**Girdi** iki biçimde kabul edilmektedir: veri kümesinden izolat seçimi veya
AMRFinderPlus ya da MicroBIGG-E biçiminde bir gen raporu dosyası. Her iki yol da
gen adları kümesine indirgenmekte ve aynı tahmin fonksiyonuna verilmektedir.

**Çıktı**, her antibiyotik için kural kararı ve gerekçesi, model kararı ve
olasılığı, ikisinin uyuşup uyuşmadığı, SHAP katkısı en yüksek beş gen ve bir
güven değerlendirmesinden oluşmaktadır.

**Güven değerlendirmesi**, yeni izolatın gen profili ile eğitim kümesindeki
izolatlar arasındaki Jaccard benzerliğine dayanmaktadır. Benzerlik eşiği 0,70
olarak alınmış; 10 ve üzeri benzer izolat bulunması "yüksek", 3 ve üzeri "orta",
aksi hâlde "düşük" güven olarak raporlanmaktadır.

**Mimari.** Dil modeli katmanı, veri, kural ve model katmanlarının hiçbirine
bağımlı değildir; yalnızca tamamlanmış tahmin sözlüğünü almaktadır. Bu, dil
modelinin tahmin sonucunu değiştirememesini mimari düzeyde güvence altına
almaktadır.

Üç farklı dil modeli arka ucu desteklenmektedir. Bunlardan biri model
gerektirmeyen şablon tabanlı bir arka uç olduğundan, uygulama dil modeli
erişilemez olduğunda da rapor üretebilmektedir.

---

## 8. Geliştirme sürecinde saptanan hatalar

Çalışmanın eleştirdiği metodolojik hata tipinin bir örneği, geliştirme sırasında
kendi kodunda saptanmıştır.

**Karbapenemaz listesi.** Meropenem kuralı başlangıçta, veri kümesinde en az 10
izolatta görülen genlerden türetilmiş sekiz alellik sabit bir liste
kullanmaktaydı. Ancak frekans filtresi bir modelleme kararıdır ve biyolojik bir
sorguya uygulanması için gerekçe yoktur. Listenin kapsamadığı 18 karbapenemaz
geni tespit edilmiştir (`blaOXA-204`, `blaVIM-1`, `blaNDM-4`, `blaKPC-4` ve
diğerleri). Kural aile düzeyinde eşleşme yapacak biçimde yeniden yazılmış ve
kuralların tam gen kümeleri üzerinde değerlendirilmesi sağlanmıştır. Meropenem
kuralının başarısı 0,897/0,896 değerlerinden 0,906/0,902'ye yükselmiştir; bu
düzeltme RQ1'in meropenem sonucunu güçlendirmiştir.

**Gen raporu okunması.** Uygulamanın dosya yükleme yolu, gerçek bir MicroBIGG-E
indirmesiyle sınandığında 54 satırlık dosyadan 29 yerine 53 gen okuduğu
görülmüştür. MicroBIGG-E çıktısı antibiyotik direnç genlerinin yanı sıra stres
yanıtı ve virülans elemanlarını da içermektedir. Okuyucu, eleman türüne göre
süzme yapacak ve farklı sütun adlandırmalarını tanıyacak biçimde düzeltilmiştir.

Her iki hata için regresyon testleri eklenmiştir.

---

## 9. Sınırlamalar

**Veri ve değerlendirme.** İzolatların %56'sının veri kümesinde akrabası
bulunmamaktadır; ana analizdeki sızıntı ölçümü bu nedenle seyrelmiştir. SNP
kümesi soy için bir vekil göstergedir. Rafine siprofloksasin kuralı veri
incelendikten sonra tasarlanmıştır. Tüm değerlendirme çapraz doğrulamayla
yapılmış, ayrı bir nihai test kümesi ayrılmamıştır. Hiperparametre araması
yapılmamıştır.

**Model.** Girdi yalnızca gen varlığı bilgisidir; kopya sayısı, ifade düzeyi ve
katalogda bulunmayan mutasyonlar kapsam dışıdır. Porin bozulması 120 ayrı
varyanta dağılmakta, bunların 108'i frekans eşiğini geçememektedir; porin
bozulması taşıyan izolatların %20'si bu nedenle modele görünmemektedir.
Meropenem modelinin `blaNDM-1` yerine, aynı hareketli elemanda taşınan `ble`
genine beş kat daha yüksek ağırlık verdiği gözlenmiştir; bu iki gen 236
izolatın 235'inde birlikte bulunmaktadır.

**Dil modeli katmanı.** Ölçüm 20 izolat ve tek bir yerel model üzerinde
yapılmıştır. Denetim fonksiyonu sezgisel bir yaklaşım kullanmakta, gen adlarını
ve sınırlı bir ifade kümesini metinde aramaktadır; dolaylı anlatımları
kaçırabilir ve yalnızca ifade edilen olguları doğrular.

**Kapsam.** AMRFinderPlus bu çalışmada çalıştırılmamış, NCBI tarafından
yayımlanan çıktıları kullanılmıştır. Çalışma tek tür ve iki antibiyotikle
sınırlıdır.

**Bu bir araştırma aracıdır ve klinik karar desteği amacıyla kullanılamaz.**

---

## 10. Sonuç ve gelecek çalışmalar

Bu çalışma, genomdan antibiyotik direnci tahmininde bildirilen başarı farkının
bileşenlerine ayrılabileceğini ve bu bileşenlerin büyüklüklerinin ölçülebildiğini
göstermiştir. Siprofloksasinde farkın üçte ikisi karşılaştırma çizgisinin
tasarımından kaynaklanmakta, makine öğrenmesinin gerçek katkısı %26 düzeyinde
kalmaktadır. Meropenemde ise model, doğru kurulmuş bir kuralın gerisindedir.

Soy sızıntısının modelin değil özellik setinin bir özelliği olduğu
gösterilmiştir. Biyolojik bilgiyle yapılan özellik seçimi hem başarıyı artırmakta
hem sızıntıyı neredeyse ortadan kaldırmaktadır. Bu sonuç, ham genom veya k-mer
tabanlı yaklaşımlarda sızıntının neden daha büyük olmasının beklendiğini de
açıklamaktadır.

Dil modeli katmanının doğruluğu ölçülmüş ve denetimsiz kullanıma uygun olmadığı
saptanmıştır.

**Gelecek çalışmalar.** Veri kümesindeki 1334 izolat için assembly erişim
numaraları mevcuttur. Pan-genom veya k-mer tabanlı özelliklerle çalışılarak
katalog dışı sinyalin gerçek bir katkı mı yoksa daha fazla soy ezberi mi olduğu
sınanabilir. İkinci bir hipotez, alel düzeyindeki özelliklerin mekanizma
düzeyinde birleştirilmesinin (tek bir "porin bozulması" veya "NDM ailesi"
özelliği) hem sızıntıyı azaltacağı hem başarıyı artıracağıdır.

---

## Kaynaklar

1. NCBI Pathogen Detection Isolates Browser.
   https://www.ncbi.nlm.nih.gov/pathogens/isolates/
2. NCBI AMRFinderPlus.
   https://www.ncbi.nlm.nih.gov/pathogens/antimicrobial-resistance/AMRFinder
3. NCBI MicroBIGG-E. https://www.ncbi.nlm.nih.gov/pathogens/microbigge
4. Wong, J. L. C. ve ark. (2019). OmpK36-mediated carbapenem resistance
   attenuates ST258 *Klebsiella pneumoniae* in vivo. *Nature Communications*,
   10, 3957. https://www.nature.com/articles/s41467-019-11756-y
5. David, S. ve ark. (2022). Widespread emergence of OmpK36 loop 3 insertions
   among multidrug-resistant clones of *Klebsiella pneumoniae*. *PLOS Pathogens*,
   18(7), e1010334. https://pmc.ncbi.nlm.nih.gov/articles/PMC9302836
6. Chen, T. ve Guestrin, C. (2016). XGBoost: A Scalable Tree Boosting System.
   *KDD '16*.
7. Lundberg, S. M. ve Lee, S.-I. (2017). A Unified Approach to Interpreting
   Model Predictions. *NeurIPS '17*.
8. Lundberg, S. M. ve ark. (2020). From local explanations to global
   understanding with explainable AI for trees. *Nature Machine Intelligence*,
   2, 56–67.
9. Pedregosa, F. ve ark. (2011). Scikit-learn: Machine Learning in Python.
   *JMLR*, 12, 2825–2830.
