POWB – Odtwarzanie obrazów kontenerów

Katalog zawiera pliki definicji Apptainer (.def) niezbędne do ponownego tworzenia obrazów kontenerów POWB.

Zamiast przechowywać duże pliki .sif w repozytorium, udostępniamy lekkie pliki definicji oraz specyfikacje środowisk Conda, które umożliwiają samodzielne odtworzenie obrazów.

Struktura repozytorium
text
main/
├── envs/
│   ├── powblast.yml
│   └── powbpython.yml
│
└── image_reconstruction/
    ├── README.md
    ├── powb-blast.def
    └── powb-python.def

Wymagania
Apptainer (wersja 4.2.1 lub kompatybilna).
Dostęp do Internetu.
Wystarczająca ilość wolnego miejsca na dysku do zbudowania obrazów.
Pliki środowisk Conda

Specyfikacje środowisk Conda znajdują się osobno w katalogu envs/:

envs/powblast.yml – zależności wymagane przez POWB-BLAST.
envs/powbpython.yml – zależności wymagane przez POWB-PYTHON.

Pliki .def odwołują się do odpowiednich plików YAML podczas procesu budowania kontenerów.

Tworzenie obrazów kontenerów

Ważne: Wszystkie polecenia należy wykonywać z głównego katalogu repozytorium (main/), aby ścieżki względne do plików środowisk Conda działały prawidłowo.

1. POWB-BLAST
bash
apptainer build powb-blast.sif image_reconstruction/powb-blast.def

2. POWB-PYTHON
bash
apptainer build powb-python.sif image_reconstruction/powb-python.def

Ważne informacje
Pliki .def opisują proces budowania obrazów kontenerów.
Pliki .yml określają wymagane pakiety i zależności Conda.
Katalogi envs/ oraz image_reconstruction/ muszą być dostępne w repozytorium.
Wygenerowane obrazy .sif nie są przechowywane na GitHubie ze względu na ich duży rozmiar.
Ponowne budowanie obrazów może dać nieco inne rezultaty, jeśli zmienią się wersje pakietów lub zewnętrzne zależności.
Cel

Takie rozwiązanie umożliwia ponowne odtworzenie obrazów kontenerów POWB bez konieczności przechowywania dużych plików binarnych .sif w repozytorium GitHub.
