# ==============================================================
# MODUL 2 - Membaca File .ab1 dan Kromatogram Sanger
# Sesi live coding
#
# PRASYARAT: Modul 1 (membaca data, data frame, function sederhana).
#
# DATA: dua file contoh .ab1 bawaan package sangerseqR
#   data/ab1/heterozygous.ab1   (sampel dengan puncak ganda)
#   data/ab1/noprintabif.ab1    (read dengan kualitas menurun di ujung)
# Keduanya bukan data penelitianmu; dipakai untuk latihan membaca format.
#
# Cara pakai: jalankan baris per baris dengan Ctrl+Enter.
# ==============================================================


# --------------------------------------------------------------
# 0. PERSIAPAN
# --------------------------------------------------------------
getwd()                      # harus berakhir "MODUL_BASIC_R"
list.files("data/ab1")       # harus muncul 2 file .ab1

# Pasang package Bioconductor (SEKALI saja per komputer; hapus # untuk menjalankan).
# Prosesnya bisa beberapa menit dan butuh internet.
# Kalau ditanya "Update all/some/none?", ketik n lalu Enter.
# install.packages("BiocManager")
# BiocManager::install(c("sangerseqR", "Biostrings"))

library(sangerseqR)
library(Biostrings)
# Pesan "Loading required package" di Console adalah informasi, bukan error.

dir.create("hasil", showWarnings = FALSE)


# --------------------------------------------------------------
# 1. MEMBUKA FILE .AB1
#    .ab1 = format ABIF: satu file berisi sinyal mentah 4 warna,
#    urutan basa (base call), skor kualitas, dan keterangan run.
# --------------------------------------------------------------
file_a <- "data/ab1/heterozygous.ab1"
file_b <- "data/ab1/noprintabif.ab1"

abif_a <- read.abif(file_a)
class(abif_a)
length(abif_a@data)            # banyak sekali "kolom" keterangan di dalamnya
head(names(abif_a@data), 20)   # sebagian nama field

# Field penting (kode empat huruf, diikuti nomor):
abif_a@data$SMPL.1             # nama sampel
abif_a@data$MODL.1             # model alat sequencer
nchar(abif_a@data$PBAS.1)      # PBAS = urutan basa (base call)
length(abif_a@data$PCON.1)     # PCON = skor kualitas (QV) tiap basa

# JANGAN menjalankan print(abif_a) atau mengetik abif_a saja:
# isinya ratusan baris dan membanjiri Console.


# --------------------------------------------------------------
# 2. BASA DAN SKOR KUALITAS MENJADI DATA FRAME
#    Field ".1" = hasil asli alat, ".2" = hasil yang sudah diedit.
#    Panjang basa (PBAS) dan kualitas (PCON) HARUS sama,
#    jadi function ini memilih pasangan yang panjangnya cocok.
# --------------------------------------------------------------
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

read_a <- ambil_read(file_a)
read_b <- ambil_read(file_b)

head(read_a, 10)
str(read_a)
table(read_a$basa)             # jumlah tiap basa (N = basa tidak terbaca)
table(read_b$basa)

# Kenapa dicek? Pada file contoh ini:
nchar(abif_a@data$PBAS.2)      # 606
length(abif_a@data$PCON.2)     # 605  -> beda satu, tidak boleh dipasangkan
nchar(abif_a@data$PBAS.1)      # 605
length(abif_a@data$PCON.1)     # 605  -> cocok, inilah yang dipakai


# --------------------------------------------------------------
# 3. RINGKASAN KUALITAS READ (lanjutan QC dari Modul 1)
# --------------------------------------------------------------
ringkas_qv <- function(df) {
  data.frame(panjang    = nrow(df),
             mean_qv    = round(mean(df$qv), 1),
             persen_q20 = round(mean(df$qv >= 20) * 100, 1),
             persen_q30 = round(mean(df$qv >= 30) * 100, 1),
             jumlah_N   = sum(df$basa == "N"))
}
ringkas_qv(read_a)
ringkas_qv(read_b)

# Banyak file sekaligus: loop dengan lapply, gabungkan dengan rbind
berkas <- list.files("data/ab1", pattern = "\\.ab1$", full.names = TRUE)
hasil_qc <- do.call(rbind, lapply(berkas, function(f) {
  cbind(file = basename(f), ringkas_qv(ambil_read(f)))
}))
hasil_qc
write.csv(hasil_qc, "hasil/qc_file_ab1.csv", row.names = FALSE)

# Profil kualitas sepanjang read: rata-rata QV per blok 50 basa
read_b$blok <- ceiling(read_b$posisi / 50)
aggregate(qv ~ blok, data = read_b, FUN = mean)
# Kualitas biasanya bagus di tengah, buruk di awal dan menurun di ujung 3'

# Grafik QV per posisi basa
warna <- ifelse(read_b$qv >= 30, "#1C9A8F",
          ifelse(read_b$qv >= 20, "#F2A541", "#D1495B"))
plot(read_b$posisi, read_b$qv, type = "h", col = warna,
     xlab = "Posisi basa", ylab = "QV (Phred)",
     main = "Kualitas per basa: noprintabif.ab1")
abline(h = c(20, 30), lty = 2)


# --------------------------------------------------------------
# 4. KROMATOGRAM
#    Kromatogram = grafik sinyal fluoresens 4 warna sepanjang read.
#    Warna: A hijau, C biru, G hitam, T merah.
#    Puncak tunggal, tinggi, dan jaraknya teratur = read bagus.
# --------------------------------------------------------------
seq_a <- readsangerseq(file_a)
class(seq_a)
slotNames(seq_a)

# makeBaseCalls(): menentukan basa utama (primer) dan basa kedua
# (sekunder) di tiap puncak. ratio = batas tinggi puncak kedua
# terhadap puncak utama agar dianggap puncak ganda.
bc_a <- makeBaseCalls(seq_a, ratio = 0.33)

# Gambar ke file PDF (trim5/trim3 = jumlah basa yang dibuang dari
# awal/akhir tampilan; width = jumlah basa per baris gambar)
chromatogram(bc_a, width = 100, height = 3,
             trim5 = 100, trim3 = 405,
             showcalls = "both",
             filename = "hasil/kromatogram_heterozygous.pdf")
# Buka file PDF-nya di folder hasil/. Garis biru muda menandai
# posisi yang dianggap puncak ganda.

# Tanpa filename, gambar tampil di panel Plots (bisa terpotong):
# chromatogram(bc_a, width = 100, trim5 = 100, trim3 = 405)


# --------------------------------------------------------------
# 5. PUNCAK GANDA: BASA UTAMA vs BASA KEDUA
# --------------------------------------------------------------
utama <- primarySeq(bc_a, string = TRUE)
kedua <- secondarySeq(bc_a, string = TRUE)
nchar(utama); nchar(kedua)         # sama panjang

u <- strsplit(utama, "")[[1]]
k <- strsplit(kedua, "")[[1]]

# Hanya lihat daerah berkualitas baik (posisi 50 sampai 250):
daerah <- 50:250
beda <- daerah[u[daerah] != k[daerah]]
length(beda)

tabel_beda <- data.frame(posisi = beda,
                         utama  = u[beda],
                         kedua  = k[beda],
                         kode   = mergeIUPACLetters(paste0(u[beda], k[beda])))
head(tabel_beda, 8)

# Posisi 103 adalah satu puncak ganda yang berdiri sendiri
# (heterozigot A/G atau campuran). Mulai sekitar posisi 208,
# kolom "beda" menjadi rapat: dua sekuens saling bertumpuk. Pola ini
# khas insersi/delesi heterozigot atau campuran dua template, dan
# perlu dicek manual di kromatogram.
tabel_beda[tabel_beda$posisi < 208, ]
sum(tabel_beda$posisi >= 208)

# Kode IUPAC untuk dua basa:
#   R = A/G    Y = C/T    M = A/C    K = G/T    S = C/G    W = A/T
mergeIUPACLetters("AG")            # "R"


# --------------------------------------------------------------
# 6. MENYIMPAN SEKUENS SEBAGAI FASTA
# --------------------------------------------------------------
# Ambil sekuens utama, buang N di ujung (tanpa trimming kualitas;
# trimming sesungguhnya dibahas di Modul 3)
fasta_a <- DNAStringSet(c(heterozygous_utama = utama))
writeXStringSet(fasta_a, "hasil/heterozygous_utama.fasta")
readLines("hasil/heterozygous_utama.fasta", n = 2)

# Sekuens dari file lain, dengan nama sampel dari field SMPL
seq_b  <- makeBaseCalls(readsangerseq(file_b), ratio = 0.33)
nama_b <- paste0("sampel_", read.abif(file_b)@data$SMPL.1)
fasta_b <- DNAStringSet(setNames(primarySeq(seq_b, string = TRUE), nama_b))
writeXStringSet(fasta_b, "hasil/noprintabif_utama.fasta")
names(fasta_b)
width(fasta_b)


# --------------------------------------------------------------
# LATIHAN MANDIRI
# --------------------------------------------------------------
# 1. Jalankan ringkas_qv() pada kedua file. Read mana yang lebih baik,
#    dan menurut kolom mana?
# 2. Dari read_b, hitung berapa basa N di 50 posisi pertama.
#    (petunjuk: sum(read_b$basa[1:50] == "N"))
# 3. Buat kromatogram noprintabif.ab1 untuk posisi sekitar 100-200
#    (trim5 = 100, trim3 = panjang read dikurangi 200).
# 4. Ubah ratio di makeBaseCalls() menjadi 0.2 dan 0.5. Apakah jumlah
#    puncak ganda berubah? Kenapa?
# 5. (Tantangan) Salin file .ab1 hasil sequencing labmu ke data/ab1/
#    lalu jalankan bagian 3 untuk membuat tabel QC semua file.
