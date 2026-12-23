# ==============================================================
# MODUL 3 - Trimming dan Konsensus Read Forward + Reverse
# Sesi live coding
#
# PRASYARAT: Modul 2 (membaca .ab1, data frame basa dan QV).
#
# DATA: data/ab1/heterozygous.ab1 dan data/ab1/noprintabif.ab1
# (file contoh bawaan package sangerseqR).
# Pasangan read Forward dan Reverse di bagian 5 adalah SIMULASI
# yang dibuat dari satu read contoh, karena file contoh tidak
# punya pasangan F dan R. Untuk data labmu, ganti dengan file
# F dan R asli.
#
# Cara pakai: jalankan baris per baris dengan Ctrl+Enter.
# ==============================================================


# --------------------------------------------------------------
# 0. PERSIAPAN
# --------------------------------------------------------------
getwd()                      # harus berakhir "MODUL_BASIC_R"
list.files("data/ab1")       # harus muncul 2 file .ab1

# install.packages("BiocManager")
# BiocManager::install(c("sangerseqR", "Biostrings"))
library(sangerseqR)
library(Biostrings)
dir.create("hasil", showWarnings = FALSE)

# Function dari Modul 2 (dijalankan ulang agar script ini berdiri sendiri)
ambil_read <- function(path) {
  a <- read.abif(path)
  for (p in c(".2", ".1")) {
    b <- a@data[[paste0("PBAS", p)]]
    q <- a@data[[paste0("PCON", p)]]
    if (!is.null(b) && !is.null(q) && nchar(b) == length(q)) {
      return(data.frame(posisi = seq_along(q),
                        basa   = strsplit(b, "")[[1]],
                        qv     = as.integer(q)))
    }
  }
  stop("PBAS dan PCON tidak sama panjang di file: ", path)
}

ringkas_qv <- function(df) {
  data.frame(panjang    = nrow(df),
             mean_qv    = round(mean(df$qv), 1),
             persen_q20 = round(mean(df$qv >= 20) * 100, 1),
             persen_q30 = round(mean(df$qv >= 30) * 100, 1),
             jumlah_N   = sum(df$basa == "N"))
}

read_a <- ambil_read("data/ab1/heterozygous.ab1")
read_b <- ambil_read("data/ab1/noprintabif.ab1")


# --------------------------------------------------------------
# 1. KENAPA PERLU TRIMMING?
#    Ujung 5' (awal) dan ujung 3' (akhir) read Sanger biasanya
#    berkualitas rendah: puncak berantakan, basa N, banyak salah baca.
#    Kalau ikut dipakai, alignment dan identifikasi jadi salah.
# --------------------------------------------------------------
ringkas_qv(read_b)

read_b$blok <- ceiling(read_b$posisi / 50)
aggregate(qv ~ blok, data = read_b, FUN = mean)

# Lihat 60 basa pertama: banyak N di awal
paste(read_b$basa[1:60], collapse = "")


# --------------------------------------------------------------
# 2. TRIMMING DENGAN JENDELA GESER (SLIDING WINDOW)
#    Ide: hitung rata-rata QV di setiap jendela (misalnya 10 basa).
#    Jendela yang rata-ratanya >= ambang dianggap "baik".
#    Simpan potongan baik terpanjang, buang sisanya di kedua ujung.
# --------------------------------------------------------------
trim_kualitas <- function(df, ambang = 20, jendela = 10) {
  n <- nrow(df)
  if (n < jendela) return(df[0, ])

  # Basa N (tidak terbaca) dianggap berkualitas 0
  kualitas <- ifelse(df$basa == "N", 0, df$qv)

  # rata-rata QV tiap jendela: jendela ke-i mencakup basa i sampai i+jendela-1
  rata <- sapply(1:(n - jendela + 1),
                 function(i) mean(kualitas[i:(i + jendela - 1)]))
  baik <- rata >= ambang
  if (!any(baik)) return(df[0, ])

  # cari rentetan jendela baik yang paling panjang
  r        <- rle(baik)
  akhir_r  <- cumsum(r$lengths)
  awal_r   <- akhir_r - r$lengths + 1
  terpilih <- which(r$values)[which.max(r$lengths[r$values])]

  mulai   <- awal_r[terpilih]
  selesai <- akhir_r[terpilih] + jendela - 1
  hasil   <- df[mulai:selesai, ]

  # buang basa N yang masih tersisa di kedua ujung
  bukan_N <- which(hasil$basa != "N")
  if (length(bukan_N) == 0) return(df[0, ])
  hasil[min(bukan_N):max(bukan_N), ]
}

trim_b <- trim_kualitas(read_b, ambang = 20, jendela = 10)
range(trim_b$posisi)             # posisi awal dan akhir yang dipertahankan
nrow(read_b); nrow(trim_b)       # panjang sebelum dan sesudah

# Bandingkan sebelum dan sesudah
rbind(sebelum = ringkas_qv(read_b[, c("posisi", "basa", "qv")]),
      sesudah = ringkas_qv(trim_b))

# Sekuens hasil trimming
paste(trim_b$basa, collapse = "")

# Dua file sekaligus:
trim_a <- trim_kualitas(read_a, ambang = 20, jendela = 10)
rbind(heterozygous = cbind(file = "heterozygous", awal = min(trim_a$posisi),
                           akhir = max(trim_a$posisi), ringkas_qv(trim_a)),
      noprintabif  = cbind(file = "noprintabif", awal = min(trim_b$posisi),
                           akhir = max(trim_b$posisi), ringkas_qv(trim_b)))


# --------------------------------------------------------------
# 3. PILIH AMBANG: TRADE-OFF PANJANG vs KUALITAS
#    Ambang lebih ketat = lebih pendek tetapi lebih akurat.
# --------------------------------------------------------------
ambang_uji <- c(10, 20, 30)
perbandingan <- do.call(rbind, lapply(ambang_uji, function(a) {
  hasil <- trim_kualitas(read_b, ambang = a, jendela = 10)
  cbind(ambang = a, ringkas_qv(hasil))
}))
perbandingan
# Tidak ada ambang yang "benar" untuk semua kasus. Ikuti standar labmu.


# --------------------------------------------------------------
# 4. READ REVERSE: HARUS DIBALIK (REVERSE COMPLEMENT)
#    Primer reverse membaca untai lawan, arahnya berlawanan.
#    Sebelum digabung dengan read forward, sekuensnya dibalik
#    dan dikomplemenkan.
# --------------------------------------------------------------
contoh <- DNAString("ATGCCGTA")
reverseComplement(contoh)          # TACGGCAT
reverse(contoh)                    # hanya dibalik (BUKAN yang kita mau)
complement(contoh)                 # hanya dikomplemenkan

# Skor kualitas read reverse ikut dibalik urutannya:
qv_contoh <- c(10, 20, 30, 40)
rev(qv_contoh)


# --------------------------------------------------------------
# 5. KONSENSUS F + R  (DATA SIMULASI)
#    Langkah: (a) bentuk read F dan R, (b) balik read R,
#    (c) sejajarkan bagian yang tumpang tindih,
#    (d) pilih basa untuk tiap posisi yang berbeda.
# --------------------------------------------------------------

# ---- (a) Simulasi pasangan F dan R dari read yang sudah di-trim ----
templat <- paste(trim_b$basa, collapse = "")     # anggap ini templat asli
qv_tpl  <- trim_b$qv
L <- nchar(templat)
L

f_akhir <- round(L * 0.65)                       # F membaca 65% pertama
r_awal  <- round(L * 0.35)                       # R membaca 65% terakhir

read_F <- substr(templat, 1, f_akhir)
qv_F   <- qv_tpl[1:f_akhir]

# Read R dibaca dari ujung lain, jadi sekuensnya sudah terbalik-komplemen
read_R <- as.character(reverseComplement(DNAString(substr(templat, r_awal, L))))
qv_R   <- rev(qv_tpl[r_awal:L])

# Sisipkan 2 kesalahan baca di daerah tumpang tindih (simulasi):
# satu di read F, satu di read R, masing-masing dengan QV rendah
tukar <- function(s, pos) {
  asli <- substr(s, pos, pos)
  baru <- if (asli == "A") "G" else "A"
  substr(s, pos, pos) <- baru
  s
}
pos_f <- r_awal + 10                  # posisi di read F (dalam daerah tumpang tindih)
read_F <- tukar(read_F, pos_f);  qv_F[pos_f] <- 8

# Posisi di read R dipilih supaya, setelah dibalik, jatuh di daerah tumpang tindih
pos_r <- nchar(read_R) - 30 + 1       # basa ke-30 dari ujung read R
read_R <- tukar(read_R, pos_r);  qv_R[pos_r] <- 9

nchar(read_F); nchar(read_R)

# ---- (b) Balik read R agar searah dengan F ----
R_balik  <- as.character(reverseComplement(DNAString(read_R)))
qv_Rbalik <- rev(qv_R)

# ---- (c) Sejajarkan: ujung F dengan awal R_balik ----
matriks <- nucleotideSubstitutionMatrix(match = 1, mismatch = -3)
aln <- pairwiseAlignment(pattern = DNAString(read_F),
                         subject = DNAString(R_balik),
                         type = "overlap",
                         substitutionMatrix = matriks,
                         gapOpening = -5, gapExtension = -2)
nmatch(aln); nmismatch(aln)            # jumlah basa cocok dan tidak cocok
pid(aln)                               # persen identitas daerah tumpang tindih

# Cek ada tidaknya insersi/delesi (tanda "-" pada hasil penyejajaran)
grepl("-", as.character(alignedPattern(aln)))
grepl("-", as.character(alignedSubject(aln)))

# Posisi daerah tumpang tindih pada masing-masing read
ps <- start(pattern(aln));  pe <- end(pattern(aln))     # di read F
ss <- start(subject(aln));  se <- end(subject(aln))     # di R_balik
c(F_mulai = ps, F_akhir = pe, R_mulai = ss, R_akhir = se)

# ---- (d) Pilih basa untuk tiap kolom tumpang tindih ----
# Aturan: sama -> pakai basa itu; beda -> pakai basa dengan QV lebih tinggi
stopifnot(!grepl("-", as.character(alignedPattern(aln))),
          !grepl("-", as.character(alignedSubject(aln))))   # contoh ini tanpa insersi/delesi
b_F <- strsplit(read_F, "")[[1]][ps:pe]
b_R <- strsplit(R_balik, "")[[1]][ss:se]
q_F <- qv_F[ps:pe]
q_R <- qv_Rbalik[ss:se]

pilih <- ifelse(b_F == b_R, b_F, ifelse(q_F >= q_R, b_F, b_R))

# Tabel kolom yang berbeda (untuk dicek manual di kromatogram)
beda <- which(b_F != b_R)
data.frame(posisi_F = (ps:pe)[beda], basa_F = b_F[beda], qv_F = q_F[beda],
           basa_R = b_R[beda], qv_R = q_R[beda], dipilih = pilih[beda])

# Susun konsensus: bagian F saja + tumpang tindih + bagian R saja
bagian_F <- substr(read_F, 1, ps - 1)
bagian_R <- substr(R_balik, se + 1, nchar(R_balik))
konsensus <- paste0(bagian_F, paste(pilih, collapse = ""), bagian_R)

nchar(konsensus)
identical(konsensus, templat)          # TRUE: kesalahan baca berhasil dikoreksi

# Ringkasan konsensus
ringkasan <- data.frame(
  panjang_F        = nchar(read_F),
  panjang_R        = nchar(read_R),
  panjang_overlap  = pe - ps + 1,
  kolom_berbeda    = length(beda),
  panjang_konsensus = nchar(konsensus)
)
ringkasan

# PERHATIAN pada data nyata:
#  - bagian di luar tumpang tindih hanya didukung SATU read
#  - kalau kolom berbeda dengan QV sama-sama tinggi, jangan dipilih
#    otomatis: periksa kromatogramnya atau tandai dengan kode IUPAC/N
#  - jika F dan R tidak tumpang tindih sama sekali, konsensus tidak bisa dibuat


# --------------------------------------------------------------
# 6. OTOMATIS DENGAN PACKAGE sangeranalyseR
#    Package ini menjalankan trimming, penyejajaran F + R, dan konsensus
#    untuk banyak file .ab1 sekaligus. Bagian ini diuji dengan
#    sangeranalyseR versi 1.20.0; hapus tanda # untuk mencoba setelah
#    package terpasang (instalasinya besar, bisa belasan menit).
#    Pesan "INFO [...]" di Console adalah log proses, bukan error.
# --------------------------------------------------------------
# BiocManager::install("sangeranalyseR")
# library(sangeranalyseR)

# Satu read dengan metode trimming M1 (modifikasi algoritma Mott)
# read_m1 <- SangerRead(inputSource = "ABIF", readFeature = "Forward Read",
#                       readFileName = "data/ab1/noprintabif.ab1",
#                       TrimmingMethod = "M1", M1TrimmingCutoff = 1e-04)
# qr <- read_m1@QualityReport
# c(awal = qr@trimmedStartPos, akhir = qr@trimmedFinishPos,
#   panjang = qr@trimmedSeqLength)

# Metode M2 (jendela geser) dengan ambang dan ukuran jendela sendiri
# read_m2 <- SangerRead(inputSource = "ABIF", readFeature = "Forward Read",
#                       readFileName = "data/ab1/noprintabif.ab1",
#                       TrimmingMethod = "M2",
#                       M2CutoffQualityScore = 20, M2SlidingWindowSize = 10)

# Pada file noprintabif.ab1 (hasil uji, parameter di atas):
#   M1                 : posisi 15 sampai 142 (127 basa)
#   M2 (QV 20, jendela 10): posisi 7 sampai 675 (668 basa)
#   trim_kualitas() kita: posisi 12 sampai 171 (160 basa)
# Metode berbeda memberi hasil berbeda. M2 membuang ujung saja sehingga
# bagian tengah yang jelek ikut tertinggal pada read ini. Selalu cek
# hasil trimming dengan kromatogram, apa pun alatnya.
# (sangeranalyseR melakukan base calling sendiri, jadi panjang mentahnya
#  sedikit berbeda: 678 basa, bukan 692.)

# Untuk pasangan F dan R, dipakai SangerContig (tidak dijalankan di sini
# karena butuh file F dan R asli dengan akhiran nama yang konsisten,
# misalnya S01_F.ab1 dan S01_R.ab1 dalam satu folder):
# contig <- SangerContig(inputSource = "ABIF", processMethod = "REGEX",
#                        ABIF_Directory = "data/ab1_pasangan",
#                        contigName = "S01",
#                        REGEX_SuffixForward = "_F\\.ab1$",
#                        REGEX_SuffixReverse = "_R\\.ab1$",
#                        TrimmingMethod = "M1")
# ?SangerContig                        # lihat semua argumen dan contohnya


# --------------------------------------------------------------
# 7. MENYIMPAN HASIL
# --------------------------------------------------------------
fasta_kons <- DNAStringSet(c(konsensus_simulasi = konsensus))
writeXStringSet(fasta_kons, "hasil/konsensus_simulasi.fasta")
readLines("hasil/konsensus_simulasi.fasta", n = 1)

write.csv(ringkasan, "hasil/ringkasan_konsensus.csv", row.names = FALSE)
write.csv(perbandingan, "hasil/perbandingan_ambang_trimming.csv", row.names = FALSE)


# --------------------------------------------------------------
# LATIHAN MANDIRI
# --------------------------------------------------------------
# 1. Jalankan trim_kualitas() pada read_a dengan ambang 20 dan 30.
#    Berapa basa yang tersisa untuk masing-masing?
# 2. Ubah jendela menjadi 5 dan 20. Bagaimana pengaruhnya pada hasil?
# 3. Pada simulasi, ubah pos_f dan pos_r ke posisi lain di daerah
#    tumpang tindih. Apakah identical(konsensus, templat) tetap TRUE?
# 4. Ubah QV kedua kesalahan menjadi sama-sama tinggi (misalnya 40).
#    Basa mana yang akhirnya dipilih, dan apakah itu aman?
# 5. (Tantangan) Bungkus langkah (a)-(d) menjadi satu function
#    buat_konsensus(read_F, qv_F, read_R, qv_R).
