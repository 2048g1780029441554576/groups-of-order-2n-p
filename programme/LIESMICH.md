# Gruppen der Ordnung 2ⁿ · p nachrechnen

Für 0 ≤ n ≤ 11 und eine ungerade Primzahl p gibt `python3 programme/anzahl.py n p`
die Summanden und die Gesamtzahl aus. Zum Beispiel liefert
`python3 programme/anzahl.py 11 3` für Ordnung 6144 die Zahl **214600161159712839**.
Dieses Einzelprogramm benötigt nur Python. Es liest die Summen aus seinen
eigenen Tabellen. Die Voraussetzung, dass p prim ist, bleibt bestehen.
Bei sehr großen p warnt es vor der begrenzten Aussagekraft des Primzahltests.
Python kann die Länge der Dezimaleingabe und -ausgabe beschränken.

## Voraussetzungen für die Prüfung

Linux auf x86-64 (für den Neulauf mit BMI2), Bash, Python 3.10 oder neuer mit Standardbibliothek,
g++ mit C++20, OpenMP und 128-Bit-Ganzzahlen, GNU time unter
`/usr/bin/time`, `cmp` und `sha256sum`. Die Programme werden mit `-march=native`
für den ausführenden Prozessor übersetzt. Das entpackte Projekt muss
Schreibzugriff auf `lauf/` erlauben. Die Prüfung verwendet höchstens fünf
Rechenthreads und ist auf 8 GiB ausgelegt. Sie braucht weder Netz noch
eine lokale GAP-Installation. Nur der Neulauf benötigt zusätzlich NumPy
zum Sortieren der Kandidatenkennungen.

## Aufruf

Aus dem Projektordner genügt einer der beiden Befehle.

```bash
bash programme/nachpruefen.sh
bash programme/nachpruefen.sh --neu
```

Auch ein Aufruf aus einem anderen Verzeichnis funktioniert. Bei Leerzeichen
den Pfad in Anführungszeichen setzen, etwa
`bash "../Meine Unterlagen/2_Projekt/programme/nachpruefen.sh"`.
Bei Erfolg steht am Ende **214600161159712839**. Bei einer Abweichung bricht die
Prüfung mit Fehlerstatus ab und nennt den betroffenen Vergleich und die Werte.

### Kurzprüfung

Die gemessenen Kurzprüfungen dauerten 14 bis 16 Sekunden. Die Laufzeit hängt von der Hardware ab.

1. Die Ausschlussregeln erzeugen die Profillisten neu. Die Prüfung vergleicht
   die gespeicherten Wege, die Exporte und die Eichwerte je Profil, bei
   nichtnormaler p-Sylowgruppe auch je Fixraumprofil. Sie unterscheidet
   fehlende Einträge von ausdrücklich berechneten Nullen bei den zyklischen Zielen.
2. Bis n = 10 rechnet sie für die normale p-Sylowgruppe die Klassen eins und zwei
   und die Fälle mit zyklischer Frattinigruppe für alle Ziele neu.
   Für die nichtnormale p-Sylowgruppe führt sie `rand.py`, `zwei.py` und
   den frisch übersetzten Rangzähler aus. Unabhängige Schritte laufen parallel.
3. Sie prüft die Summen in `anzahl.py`, das Existenzkriterium, die
   Kommandozeile und den mitgelieferten Katalog bis Ordnung 50000.
   Die 11163 Gesamtsummen für 0 ≤ n ≤ 9 stimmen überein. Der Vergleich
   prüft die Beiträge nur in Kombination. Für 14 Ordnungen mit n = 10
   und acht mit n = 11 fehlt dort ein Wert, darunter 3072 und 6144.
4. Bei n = 11 vergleicht sie die 633 normalen Beiträge mit den Profilen und
   Exporten. Sie prüft 432 positive Einzelwerte für p = 3 und 191 für p ≥ 5
   zwischen Aufbau und Fixpunkten. Summenzeilen werden getrennt geprüft.
   Für p = 3 liest sie die 25 und 49 Teile in `daten/wirkung/n11b/`,
   bildet die Ordnungs- und Profilsummen neu und rekonstruiert aus den
   16-Byte-Kennungen die Gesamtfolge je Dimension. Sie vergleicht deren
   Prüfsumme und führt die geprüften Zwischentabellen mit Klasse zwei
   durch `zusammen11b.py` in einem frischen Ordner zusammen.
   Im ZIP liegt jede Kennung als Zeile mit 32 Hexziffern in einer
   Datei mit Endung `.ids.hex`. Die Prüfung rekonstruiert die ursprünglichen
   Bytes nur in der Arbeitskopie und prüft sie gegen die Protokolle.
   `beweis/tabellen.py --check` vergleicht die erzeugten Tabellen beider
   Sprachen mit den CSV-Dateien, ohne etwas zu überschreiben.

### Vollständiger Neulauf

Der Neulauf bis n = 10 dauerte 5 Minuten und 45 Sekunden. Er übersetzt alle C++-Zähler der
Hauptwege aus den Quellen. Jeder Weg durchläuft zuerst die kleineren
Ordnungen. Für n = 10 erfasst er alle 70 Profile für a₁ und alle 242
Paare aus Profil und Ziel für j ≥ 2. Für bⱼ vergleicht er den
schichtweisen Aufbau bei zwei Einstellungen mit der Fixpunktrechnung
und den Randfällen. Für j = 1 zählt er zusätzlich die Erweiterungen vom
Index zwei aus 16 Gruppenlisten. Die beiden Einstellungen des Aufbaus
sind Varianten desselben Verfahrens.

Für n = 11 folgen 109 Profile für jedes der Ziele j = 0, 1 und 415 weitere
Profil-Ziel-Paare. Die beiden Wege für die nichtnormalen Fälle werden
jeweils vollständig ausgeführt. Die Index-zwei-Kontrolle endet bei n = 10.

Für p = 3 baut `bau11b.sh` den Zähler `wirkung11b.cpp` mit Quellkennung.
`lauf11b.py` rechnet zuerst bis n = 10, danach bis n = 11. Die Zwischenstände
stehen in `daten/wirkung/aufbau-11/zeiten_p3_j*.txt` im neuen Arbeitsordner.
`teile11b.py` verlangt alle Teile des Plans und prüft zusätzlich die
Eindeutigkeit der Kennungen über alle Dimensionen je j. Die Kontrolle
betrifft die erzeugte Folge. Die Vollständigkeit des Erzeugers ist in
Kapitel 2 begründet. `klasse2b.py` startet die Klasse-2-Zähler. Die
Arbeitskopie übergibt für j = 1 die gespeicherten GAP-Tafeln aus
`daten/wirkung/eich11b/p3_j1/` und `daten/wirkung/n11b/` an die
unveränderten Zähler. Die Zusammenführung vergleicht kleinere Ordnungen
und jede Zielzeile. Für n = 11 dienen die neu berechneten Fixpunkte dazu.

Die normalen Fälle mit Eichung und gespeichertem Vorwert für die Rückführung
auf n = 10 dauerten 11 Minuten 41 Sekunden, die Fixpunktrechnung mit Eichung
4 Minuten 6 Sekunden. Der frühere Aufbau für p = 3 benötigte rund 18 Minuten
mit vier bis fünf Threads, der separate Lauf mit Kennungen 19 Minuten mit
vier Threads. Dies sind Einzelmessungen.

Das Protokoll `lauf/neulauf.log` enthält Uhrzeiten und den Namen des
neuen Ordners `lauf/neu-…/`. Dort liegen die neuen Zahlen in `a.csv`
und `b.csv` sowie `a11.csv` und `b11.csv`, außerdem Quellen, Eingaben,
Programme und Einzelprotokolle.
Die ursprünglichen Ergebnisse bleiben erhalten und dienen zum Vergleich.
Der temporäre Ordner einer erfolgreichen Kurzprüfung wird entfernt.

## Dateien und Grenzen

- `programme/` enthält Quellen und Prüfskripte. `basisdateien.txt`
  nennt die benötigten Dateien relativ zu `basis4096/`.
- `daten/` enthält Eingaben und Rechenprotokolle, `daten/eichung/`
  die kleinen Vergleichsordnungen und `daten/extern/` den Katalog.
  `ergebnisse/` enthält die zusammengeführten CSV-Tabellen.
- In den Ergebnissen bedeuten A, Bⱼ und Hⱼ die Summanden a₀, aⱼ und bⱼ.
  In den Eichdateien steht hinter B und H die Ordnung 2ʲ des zyklischen
  Ziels. Beispielsweise bedeutet H2 dort b₁.
- Der Rangzähler verwendet in der Arbeitskopie geprüfte vorzeichenbehaftete
  128-Bit-Arithmetik. Er bricht bei Überlauf oder nicht exakter Division ab.
  Seine Zahlen werden mit der gespeicherten GMP-Rechnung verglichen.
- Beide Stufen setzen die mitgelieferten Gruppen-, Automorphismen- und
  Konjugationsklassenlisten voraus. Sie erzeugen diese Eingaben und die
  externen Eichwerte nicht neu. Auch der Neulauf wiederholt nur die
  beschriebenen Wege. Er prüft weder n > 11 noch die mathematischen
  Beweise formal.
