# Biyoloji rehberi

Bu projeyi anlatırken ihtiyaç duyacağın her biyolojik kavram, sıfırdan. Biyoloji
bilgisi varsaymıyor.

---

## 1. Temel: antibiyotik nasıl öldürür

Bakteri tek hücreli bir canlı. Yaşamak için iki şeye ihtiyacı var: **sağlam bir
duvar** (yoksa içerideki basınçla patlar) ve **DNA'sını kopyalayabilmek** (yoksa
çoğalamaz).

Antibiyotikler bu ihtiyaçlardan birini hedefler. Bizim iki ilacımız iki farklı
şeyi vuruyor:

| İlaç | Sınıf | Neyi hedefler |
|---|---|---|
| **Meropenem** | Karbapenem (bir beta-laktam) | Hücre duvarını ören enzimler |
| **Siprofloksasin** | Florokinolon | DNA'yı kopyalayan enzimler |

**Meropenem** hücre duvarını ören enzimlere (penisilin bağlayan proteinler,
kısaca PBP) yapışır. Duvar örülemez, bakteri şişer ve patlar.

**Siprofloksasin** DNA kopyalanırken devreye giren iki enzimi bloke eder. DNA
çift sarmal halinde dolanmış durumda; kopyalamak için açılması, sonra tekrar
toparlanması gerekir. Bu işi **DNA giraz** ve **topoizomeraz IV** yapar.
Siprofloksasin bunları işin ortasında kilitler, DNA kopyalanamaz.

Bu fark projenin tamamını açıklıyor, aşağıda tekrar geleceğiz.

---

## 2. Direnç nasıl oluşur — dört yol

| Yol | Nasıl | Örnek |
|---|---|---|
| **İlacı parçala** | Bir enzim ilacı kesip işe yaramaz hale getirir | Karbapenemazlar |
| **İçeri alma** | Zardaki delikleri kapat | Porin kaybı |
| **Dışarı pompala** | İlacı aktif olarak dışarı at | Efluks pompaları |
| **Hedefi değiştir** | İlacın yapışacağı yerin şeklini boz | QRDR mutasyonları |

Meropenem direnci çoğunlukla **birinci** yolla olur, siprofloksasin direnci
**dördüncü** yolla.

---

## 3. Genler nereden geliyor

İki kaynak var ve bu ayrım projede çok önemli:

**Mutasyon (kromozomda).** Bakterinin kendi genindeki bir harf değişir. Hedefin
şekli bozulur. `gyrA_S83I` böyle bir şey — bakteri yeni bir gen almadı, kendi
genini değiştirdi. Yavaş birikir, yavrulara geçer.

**Kazanım (plazmitle).** Bakteri dışarıdan hazır bir gen alır. Plazmit, ana
kromozomdan ayrı duran küçük halka şeklinde bir DNA parçası. Bakteriler
plazmitleri birbirine **verebiliyor** — akraba olmayan türler arasında bile.
`blaNDM-1` böyle gelir.

İkinci yol projenin anahtarı: **plazmitler tek gen taşımaz, gen kümesi taşır.**

- **Transpozon** — DNA'nın bir yerden başka yere zıplayabilen parçası
- **İntegron** — gen toplayıcı bir yapı; direnç genlerini sıraya dizer

Bir bakteri plazmit aldığında içindeki on direnç genini birden alır. Bu yüzden
sülfonamid direnç geni ile karbapenemaz aynı bakterilerde birlikte görünür —
**aralarında hiçbir biyolojik ilişki olmadan.**

Bu projede ölçtüğün "nedensel olmayan genlerin %50,5 dikkat payı" tam olarak bu.

---

## 4. Gen adları nasıl okunur

### Önekler ne anlama geliyor

| Önek | Açılımı | Hangi ilaç |
|---|---|---|
| `bla` | **b**eta-**la**ctamase | Beta-laktamlar (penisilin, sefalosporin, karbapenem) |
| `aac` | aminoglycoside **ac**etyltransferase | Aminoglikozitler |
| `aph` | aminoglycoside **ph**osphotransferase | Aminoglikozitler |
| `aadA` / `ant` | **a**minoglycoside **ad**enylyltransferase | Streptomisin, spektinomisin |
| `sul` | **sul**fonamide | Sülfonamitler |
| `dfrA` | **d**ihydro**f**olate **r**eductase | Trimetoprim |
| `cat` | **c**hloramphenicol **a**cetyl**t**ransferase | Kloramfenikol |
| `mph` | **m**acrolide **ph**osphotransferase | Makrolitler |
| `tet` | **tet**racycline | Tetrasiklinler |
| `qnr` | **q**ui**n**olone **r**esistance | Kinolonlar |
| `oqx` | **o**la**q**uindo**x** efflux | Çoklu (doğal pompa) |
| `fosA` | **fos**fomycin | Fosfomisin |
| `arr` | ADP-**r**ibosyl**r**ansferase, **r**ifampin | Rifampin |
| `ble` | **ble**omycin | Bleomisin |
| `qacE` | **q**uaternary **a**mmonium **c**ompound | Dezenfektanlar |

Enzim adının sonundaki ek ne yaptığını söylüyor: **-ase** = enzim,
**acetyl-** = asetil grubu takar, **phospho-** = fosfat takar,
**adenylyl-** = adenil takar. Hepsi aynı mantık: ilaca bir şey yapıştırıp
işe yaramaz hale getirmek.

### Alel numaraları

`blaKPC-2`, `blaKPC-3`, `blaKPC-4`... Aynı ailenin biraz farklı sürümleri.
Numara keyfi, keşfedilme sırası. **Aynı işi yaparlar** — projenin kural
hatası tam burada çıkmıştı: liste `blaKPC-2` ve `-3`'ü biliyordu, `blaKPC-4`'ü
bilmiyordu, oysa üçü de karbapenemaz.

Numarasız yazılmışsa (`blaKPC`, `blaOXA`) AMRFinderPlus hangi alel olduğunu
çözememiş demektir — genelde dizi eksik kalmıştır.

### Nokta mutasyonları

`gyrA_S83I` şöyle okunur: **GyrA proteininin 83. aminoasidi, S iken I olmuş.**

Aminoasitler tek harfle yazılır:

| | | | | | |
|---|---|---|---|---|---|
| A alanin | D aspartat | E glutamat | F fenilalanin | G glisin | H histidin |
| I izolösin | K lizin | L lösin | M metiyonin | N asparajin | P prolin |
| Q glutamin | R arjinin | S serin | T treonin | V valin | W triptofan |
| Y tirozin | C sistein | | | | |

Özel ekler:

| Ek | Anlamı | Örnek |
|---|---|---|
| `fs` | **f**rame**s**hift — okuma çerçevesi kaymış, bundan sonrası saçmalık | `ompK35_E42RfsTer47` |
| `Ter` | **Ter**mination — dur kodonu, protein burada kesiliyor | `ompK35_Q273Ter` |
| `ins` | **ins**ertion — araya ekleme | `ompK36_A275insTer9` |
| `del` | silme | — |

Örnek çözümlemeler:

- `ompK35_E42RfsTer47` → 42. pozisyonda glutamat arjinine dönmüş, çerçeve
  kaymış, 47'de dur kodonu gelmiş. **Protein 47 aminoasitte bitmiş** (normali
  337). Yani porin yok.
- `ompK36_D135DGD` → 135. pozisyondaki D, "DGD" olmuş. Araya **GD eklenmiş**.
  Protein var ama deliği daralmış.
- `parC_E84K` → 84. aminoasit glutamattan lizine dönmüş.

---

## 5. Meropenem direnci

### Karbapenemazlar — ilacı parçalayan enzimler

Beta-laktamazlar **Ambler sınıfları** denen dört gruba ayrılır. Üçü bizi
ilgilendiriyor:

| Sınıf | Genler | Nasıl çalışır | Not |
|---|---|---|---|
| **A** | `blaKPC-*` | Serin aminoasidiyle keser | Avibaktam engelleyebilir |
| **B** (metallo-) | `blaNDM-*`, `blaVIM-*`, `blaIMP-*` | Çinko iyonu kullanır | Avibaktam işe yaramaz; aztreonamı parçalamaz |
| **D** | `blaOXA-48`, `-181`, `-232`, `-204` | Serin, ama zayıf | Karbapenemleri yavaş hidrolize eder |

Sınıf D'nin zayıflığı senin verinde görünüyor: `blaOXA-204` taşıyan 9 izolatın
8'i meropeneme **duyarlıydı**.

### Tuzak: her `bla` karbapenemaz değil

| Gen | Ne yapar | Karbapenemaz mı |
|---|---|---|
| `blaOXA-1`, `-2`, `-9`, `-10` | Dar etkili oksasilinaz | **Hayır** |
| `blaCTX-M-15` | ESBL, sefalosporinleri parçalar | **Hayır** |
| `blaSHV-11` | *Klebsiella*'da doğal, geniş etkili | **Hayır** |
| `blaSHV-12` | ESBL | **Hayır** |
| `blaTEM-1` | Penisilinaz | **Hayır** |

**ESBL** = Extended-Spectrum Beta-Lactamase, geniş spektrumlu beta-laktamaz.
Sefalosporinleri parçalar, karbapenemleri parçalayamaz. Karbapenemler zaten
ESBL'lere karşı geliştirildi.

`blaOXA-1` ile `blaOXA-48` ön eki aynı, sınıfı aynı (D), ama biri karbapenemaz
değil diğeri. Kuraldaki istisnanın sebebi bu.

### Porinler — ilacın kapısı

**Porin** = dış zarda bulunan, küçük moleküllerin geçtiği protein kanal.
*Klebsiella*'nın iki ana porini var: **OmpK35** ve **OmpK36**.

Meropenem hücreye bu deliklerden giriyor. Delik kapanırsa ilaç içeri giremez —
**ortada hiç enzim olmadan direnç oluşur.**

İki şekilde bozulur:
- **Kırpılma** (`ompK35_E42RfsTer47`) — protein yarıda kesilmiş, delik hiç yok
- **Daralma** (`ompK36_D135DGD`) — delik var ama dar, ilaç zor geçiyor

Porin kaybı tek başına genelde orta düzey direnç verir; bir beta-laktamazla
birleşince yüksek direnç çıkar. SAMN02141982 demo vakanda gördüğün şey buydu:
karbapenemaz güvenle çağrılamamış, ama iki porin de bozuk, ve izolat dirençli.

---

## 6. Siprofloksasin direnci

### QRDR — hedefin kendisindeki mutasyonlar

**QRDR** = Quinolone Resistance Determining Region, yani "kinolon direncini
belirleyen bölge". İlacın enzime yapıştığı yer. Oradaki bir aminoasit
değişirse ilaç oturamaz.

İki enzim, iki gen:

| Gen | Protein | Tipik mutasyonlar |
|---|---|---|
| `gyrA` | DNA giraz A alt birimi | 83. ve 87. pozisyonlar |
| `parC` | Topoizomeraz IV C alt birimi | 80. ve 84. pozisyonlar |

**Kritik nokta — mutasyonlar sırayla birikir.** Önce `gyrA`, sonra `parC`.
Tek mutasyon genelde klinik eşiği geçmez; iki tane olunca direnç kesinleşir.

Senin kendi verinde ölçtüğün:

| QRDR mutasyonu | İzolat | Dirençli |
|---|---|---|
| 0 | 510 | %38 |
| 1 | 124 | %32 |
| 2 | 417 | **%99,3** |
| 3 | 311 | **%99,7** |

Kademeli artış yok, **keskin bir eşik** var. Rafine kuralın buradan çıktı.

Sıralı birikim yüzünden `parC` mutasyonu varsa `gyrA` da neredeyse kesin
vardır. Bu yüzden SHAP'ta `parC_S80I` birinci sırada — "çift mutasyonlu"
demenin kısa yolu.

### PMQR — plazmitle gelen kinolon direnci

**PMQR** = Plasmid-Mediated Quinolone Resistance. Mutasyon değil, dışarıdan
alınan gen. Tek başına **düşük seviye** direnç verir ama eşiği geçirmeye
yetebilir.

| Gen | Nasıl çalışır |
|---|---|
| `qnrA`, `qnrB`, `qnrS` | Girazı fiziksel olarak kaplar, ilaç yaklaşamaz |
| `aac(6')-Ib-cr` | İlacı asetilleyip etkisizleştirir |

`aac(6')-Ib-cr` özel bir durum: normal `aac(6')-Ib` sadece aminoglikozitleri
vurur. **İki aminoasit** farkıyla oluşan `-cr` varyantı ayrıca siprofloksasini
de asetilliyor. (`cr` = **c**iprofloxacin **r**esistance.) Projenin testlerinde
bu ayrımı kontrol eden bir test var.

Senin verinde: QRDR mutasyonu olmayan izolatlarda PMQR yoksa direnç %4,9,
PMQR varsa **%70**.

### Efluks — `oqxA` / `oqxB`

Pompa genleri. *K. pneumoniae*'nin neredeyse hepsinde **doğal olarak** var.
Herkeste olan bir şey ayırt edici olamaz, o yüzden hiçbir kurala alınmadı.

**Doğal (intrinsik) direnç** = türün kendisinde zaten olan.
**Kazanılmış direnç** = sonradan edinilen. Projede önemsediğimiz ikincisi.

---

## 7. Projede göreceğin diğer genler

Bunların siprofloksasin ve meropenemle **ilgisi yok**. SHAP'ta çıkmalarının
sebebi aynı plazmitlerde seyahat etmeleri.

| Gen | Hangi ilaç |
|---|---|
| `aac(3)-IVa` | Gentamisin |
| `aadA1`, `aadA2` | Streptomisin, spektinomisin |
| `aph(3'')-Ib`, `aph(6)-Id` | Streptomisin (ikili her zaman birlikte) |
| `aph(3')-VI` | Amikasin, kanamisin |
| `aph(4)-Ia` | Higromisin |
| `aac(6')-Ib` | Amikasin, kanamisin, tobramisin |
| `sul1`, `sul2`, `sul3` | Sülfonamitler |
| `dfrA12`, `dfrA50` | Trimetoprim |
| `catA2`, `catB3` | Kloramfenikol |
| `mph(A)`, `mrx(A)` | Makrolitler (eritromisin, azitromisin) |
| `arr-3` | Rifampin |
| `fosA` | Fosfomisin (*Klebsiella*'da doğal) |
| `ble` | Bleomisin |
| `tet(D)` | Tetrasiklin |
| `emrD` | Çoklu (efluks pompası) |
| `qacEdelta1` | Dezenfektanlar (kuaterner amonyum) |
| `phoQ_D438N` | Kolistin (zar yapısını değiştirir) |

### İki tanesini özellikle bil

**`ble`** — bleomisin direnç geni. `blaNDM` ile **aynı hareketli elemanda yan
yana** taşınıyor. Senin verinde `ble` taşıyan 236 izolatın 235'inde `blaNDM` de
var (%99,6). Model bu yüzden meropenem tahmininde `ble`'ye `blaNDM-1`'den beş
kat fazla ağırlık veriyor. Doğru cevabı veriyor ama bleomisin direncine bakarak.

**`sul1` + `qacEdelta1`** — bu ikili **sınıf 1 integronun değişmez kuyruğu**.
Nerede görürsen orada bir integron vardır, içinde de başka direnç genleri.
Genlerin neden birlikte seyahat ettiğinin somut kanıtı.

---

## 8. Veri terimleri

| Terim | Anlamı |
|---|---|
| **İzolat** | Bir hastadan/kaynaktan alınıp üretilmiş tek bakteri örneği |
| **BioSample** | NCBI'nin o örneğe verdiği numara (`SAMN02141982`) |
| **Assembly** | Dizileme parçalarının birleştirilmiş hali = genom |
| **Contig** | Assembly'nin kesintisiz tek parçası. Bir genom 20-100 contig'e bölünmüş olabilir |
| **AST** | Antimicrobial Susceptibility Testing — laboratuvarda ilaç denemesi |
| **MIC** | Minimum Inhibitory Concentration — bakteriyi durduran en düşük ilaç dozu |
| **Breakpoint** | MIC'in hangi değerinin "dirençli" sayılacağı sınırı (EUCAST/CLSI belirler) |
| **R / S / I** | Resistant / Susceptible / Intermediate |
| **SDD** | Susceptible-Dose Dependent — yüksek dozda duyarlı |
| **ND** | Not Determined |
| **SNP** | Single Nucleotide Polymorphism — tek harflik DNA farkı |
| **SNP cluster** | NCBI'nin neredeyse aynı genomları kümelemesi. Projede **soy** göstergesi olarak kullandık |
| **Soy / klon** | Ortak atadan gelen, birbirine çok benzeyen bakteriler |
| **MDR** | Multidrug-Resistant — çok ilaca dirençli |

**SNP cluster neden önemli:** bakteriler eşeysiz çoğalır, yani yavru anneyle
neredeyse birebir aynıdır. Veri tabanları aynı soydan yüzlerce bakteri içerir.
Rastgele bölme yaparsan test setindeki bakterinin ikizi eğitim setinde kalır;
model direnci değil soyu tanır. **Projenin tüm meselesi bu.**

---

## 9. AMRFinderPlus terimleri

AMRFinderPlus, NCBI'nin genomda direnç geni arayan programı. Çıktısındaki
sütunlar:

| Sütun | Anlamı |
|---|---|
| **Element symbol** | Gen adı (`blaKPC-2`) veya mutasyon adı (`gyrA_S83I`) |
| **Type** | `AMR` (antibiyotik), `STRESS` (metal, dezenfektan), `VIRULENCE` |
| **Class / Subclass** | Hangi ilaç sınıfına karşı |
| **Method** | Genin nasıl bulunduğu — güvenilirlik göstergesi |

**Method değerleri** (sonundaki P = protein, X/N = nükleotit aramasıyla
bulundu):

| Değer | Anlamı | Projede |
|---|---|---|
| `ALLELEX` / `ALLELEP` | Birebir eşleşme, alel kesin | **Kabul** |
| `EXACTX` / `EXACTP` | Birebir eşleşme, alel numarası yok | **Kabul** |
| `BLASTX` / `BLASTP` | Yakın eşleşme | **Kabul** |
| `POINTX` / `POINTP` / `POINTN` | Nokta mutasyonu bulundu | **Kabul** |
| `PARTIALX` / `PARTIAL_CONTIG_ENDX` | Gen yarım — genelde contig kenarında kesilmiş | **Elendi** |
| `HMM` | Sadece profil eşleşmesi, zayıf kanıt | **Elendi** |
| `INTERNAL_STOP` | Gen var ama içinde dur kodonu — muhtemelen çalışmıyor | **Elendi** |

NCBI'nin Isolates Browser'ında aynı bilgi farklı kelimelerle: `COMPLETE`,
`POINT`, `PARTIAL`, `PARTIAL_END_OF_CONTIG`, `MISTRANSLATION`, `HMM`. Projede
`COMPLETE` ve `POINT` alındı — tüm çağrıların %94,6'sı.

**Neden yarım genler elendi:** contig kenarında kesilmiş bir gen, genin orada
olduğunu kanıtlamaz. SAMN02141982'de `blaKPC` tam böyle — karbapenemaz muhtemelen
var ama assembly onu yarıda bırakmış, o yüzden sayılmadı.

---

## 10. Hocanın sorabilecekleri

**"Neden bu iki antibiyotik?"**
Zıt mekanizmalar. Meropenem direnci tek gene bağlı, siprofloksasin direnci
birikimli. Kuralın ne zaman yettiğini ve ne zaman yetmediğini aynı veride
göstermek için.

**"`blaOXA-1` neden karbapenemaz listesinde yok?"**
Dar etkili oksasilinaz. Ön eki `blaOXA-48` ile aynı, sınıfı aynı, ama
karbapenemleri hidrolize etmiyor.

**"Nedensel gen ayrımını sen yaptın, keyfi değil mi?"**
Etiketleme veriye bakılmadan, literatürden yapıldı. Sonra deney bağımsız olarak
doğruladı: nedensel genlerde sızıntı −0,008, nedensel olmayanlarda −0,026.
Rastgele etiketleseydik ikisi aynı davranırdı.

**"Model gerçekten biyolojiyi mi öğreniyor?"**
Kısmen. İlk dört SHAP sırası nedensel genler. Ama dikkatinin yarısı birlikte
taşınan genlerde, ve meropenemde `blaNDM-1` yerine yanındaki `ble` genini
kullanıyor. Doğru cevap, kısmen yanlış gerekçe — ve bunu ölçtük.

**"Porin kaybı neden kuralda yok?"**
Kural, katalogdaki direnç genlerinin ne kadarını açıkladığını ölçmek için var.
Porin kaybı katalogda bir "direnç geni" olarak durmuyor — tam da bu yüzden
kuralın göremediği, modelin görebildiği bir mekanizma örneği.

**"AMRFinderPlus'ı kendin çalıştırdın mı?"**
Hayır. Bioconda paketi yalnızca Linux/macOS, Docker/WSL yolu demo haftasında
taşınmayacak kadar riskliydi. Uygulama AMRFinderPlus çıktısını **kabul ediyor**,
üretmiyor. NCBI zaten tüm izolatlar için çalıştırıp sonuçları yayımlıyor.
