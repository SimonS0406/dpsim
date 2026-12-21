# IEEE9-Notebooks und C++-Beispiele

Das [EMT-Notebook](EMT_Ph3_IEEE9_Validation_Cases.ipynb) enthält die Fallauswahl für die [C++-Sammlung](../../../dpsim/examples/cxx/Circuits/EMT_Ph3_IEEE9_Validation_Cases.cpp). Beim Ausführen aller Zellen läuft zuerst der Python-Referenzfall mit drei Norton-Maschinen und drei RX-Lasten für 0,1 s. Er prüft Spannungen, Frequenzen, Zeitraster, endliche Werte und Iterationsgrenzen. Weitere Fälle lassen sich einzeln oder gemeinsam starten. Die Ergebnisse liegen unter `logs/IEEE9_Notebook/`.

Drei Notebooks prüfen zusätzliche Aspekte des Netzes.

- Der [SP/DP/EMT-Vergleich](IEEE9_SynGen4OrderVBR_AVR_Governor_RXLoad_SP_DP_EMT.ipynb) vergleicht Spannungen und Generatorzustände in drei Simulationsdomänen.
- Der [ePowerSim-Leistungsfluss](PF_IEEE9_SynGen_PQLoad.ipynb) prüft den Arbeitspunkt mit Synchronmaschinen und PQ-Lasten.
- Der [Bisseling-Leistungsfluss](PF_IEEE9_GFM_GFL_ConstZLoad.ipynb) vergleicht Einspeisungen und Spannungen bei konstanten Lastimpedanzen.

## EMT-Fälle starten

Ohne Argumente startet das Programm die in `main()` aktivierten Fälle. Mit `--list` zeigt es alle verfügbaren Namen an. `--case` startet genau einen Fall mit den angegebenen DPSim-Optionen.

```bash
cmake -S . -B build
cmake --build build --target EMT_Ph3_IEEE9_Validation_Cases
exe=build/dpsim/examples/cxx/EMT_Ph3_IEEE9_Validation_Cases
"$exe" --list
"$exe" --case EMT_Ph3_IEEE9_SynGen4OrderNorton_RXLoad --duration 1
```

Die folgenden Tabellen lassen bei EMT-Fällen das gemeinsame Präfix `EMT_Ph3_IEEE9_` weg. PQ-Fälle sind für die Diagnose vorgesehen. Nach Erreichen der Iterationsgrenze lassen sich aus den Kurven keine verlässlichen Aussagen zur physikalischen Stabilität ableiten.

## Begriffe

- **SynGen4Order / SynGen9Order:** Synchrongenerator 4. bzw. 9. Ordnung. AVR und Governor können zusätzliche Reglerzustände hinzufügen.
- **VBR:** Voltage Behind Reactance; **Norton:** hier der Generatoradapter mit Norton-Einspeisung und den vier Zuständen des ePowerSim-Maschinenmodells. Es sind verschiedene Implementierungen.
- **PQLoad:** konstante Wirk- und Blindleistung mit spannungsabhängigem Strom; **RXLoad:** konstante Impedanz aus parallelen R/L-Zweigen; **ConstZLoad:** konstante Impedanz, im Powerflow als Shunt.
- **GFM:** netzbildender Wechselrichter; **GFL:** netzfolgender Wechselrichter. Eine **GFLLoad** betreibt einen GFL mit negativem Einspeisesollwert als Verbraucher.
- **SSN:** State-Space Nodal; **AVR:** Spannungs-/Erregungsregelung; **Governor:** Turbinen-/Drehzahlregelung.
- **Prüfung:** numerischer Vergleich mit konkretem Kriterium. **Auswertung/Studie:** Darstellung und Untersuchung des Verhaltens ohne automatischen Fehlervergleich mit einer externen Zeitreihe.

## Modellherkunft und Änderungen

Die zusätzliche Modellspalte nennt die verwendeten Klassen und Regler. Nicht weiter qualifizierte elektrische EMT-Klassen gehören zu `CPS::EMT::Ph3`; `Signal::...` gehört zu `CPS::Signal`. **Parametriert** bedeutet: eine im aktuellen Branch vorhandene Klasse wird anders eingestellt oder initialisiert. **Neu portiert** bedeutet: eine eigene C++-Klasse bildet Gleichungen bzw. Regler einer externen Implementierung nach. **Korrigiert** bezeichnet eine Änderung an Initialisierung oder Solverkopplung. Eine vorhandene Klasse im Branch ist damit nicht automatisch eine unveränderte Upstream-DPSim-Klasse.

Zusätzlich zu den Netzreferenzen ist für die **SSN-Regler** im Repository folgende Herkunft dokumentiert:

- **Gao et al. (2022):** [Stability Analysis of Grid-Following and Grid-Forming Converters Based on State-Space Model](https://doi.org/10.23919/IPEC-Himeji2022-ECCE53331.2022.9806934), IPEC-Himeji, S. 422–428. Grundlage der GFM-/GFL-Zustandsraum-Reglerstrukturen laut `Examples.h` und Modelldokumentation.
- **Yazdani und Iravani (2010):** [Voltage-Sourced Converters in Power Systems: Modeling, Control, and Applications](https://doi.org/10.1002/9780470551578). In der Modelldokumentation als Grundlage der inneren Regelkreise und des LC-Filters angegeben; ein Fachbuch, kein IEEE9-Netzpaper.

Damit können **Netzreferenz und Reglerreferenz verschieden sein**: Die Kenyon-SSN-Beispiele kombinieren Kenyons Netz mit den angepassten SSN-Reglern nach Gao/Yazdani. Das separate `InverterKenyon2021` bildet dagegen die Regler des Kenyon-PSCAD-Projekts nach. Die Zuordnung beschreibt die dokumentierte Herkunft und den aktuellen Code; eine unveränderte oder quantitativ identische Umsetzung der Paper-Regler wird damit nicht behauptet.

## ePowerSim nach Yusuff und Mosetlhe (2025)

Paper: [Development of an Open-Source Package (ePowerSim.jl) for Static, Quasi-Static, and Dynamic Simulation of Electric Power Systems](https://www.mdpi.com/1996-1073/18/23/6289), *Energies* 18(23), 6289; DOI [10.3390/en18236289](https://doi.org/10.3390/en18236289).

Unsere gemeinsame Basis ist der IEEE9-Arbeitspunkt aus Tabellen 2/3 sowie das [MATPOWER-Netz der Autoren](https://github.com/DSI-NRF-PENO/ePowerSim.jl/blob/9e64b72b2fdff2d072a715ed1bdd2bdd06db1586/data/matpower-data/case9.m). In diesen Beispielen: 345-kV-Netzbasis und 60 Hz. Die Norton-Maschinen übernehmen das vierzuständige Modell `SM_2axis_cb_v6` aus dem angegebenen Softwarestand. Die VBR- und Wechselrichtervarianten verwenden andere Komponenten auf diesen Netzdaten.

| Beispiel | Dateien | Was wird geprüft oder untersucht? | Genaue Modelle, Regler und Anpassungen |
|---|---|---|---|
| `PF_IEEE9_SynGen_PQLoad` | [Notebook](PF_IEEE9_SynGen_PQLoad.ipynb), [C++](../../../dpsim/examples/cxx/Circuits/PF_IEEE9_SynGen_PQLoad.cpp) | **Paper-Arbeitspunktvergleich:** 1 Slack-/2 PV-Generatorequivalente und 3 PQ-Lasten. Prüft NR-Konvergenz und unabhängig berechnete Spannungen, Winkel sowie P/Q gegen Tabellen 2/3. Assertions: maximal 1e-5 pu Spannung, 1e-3 Grad Winkel sowie 1e-3 MW/Mvar. Die Winkeltoleranz ist eine gewählte Vergleichstoleranz; die Herkunft der verbleibenden Differenz ist offen. | `SP::Ph1::SynchronGenerator` als Slack/PV und `SP::Ph1::Load` als PQ-Bus; `SP::Ph1::PiLine`/`Transformer`. **Parametriert** aus ePowerSim-Netzdaten. Statische PF-Modelle; keine dynamischen AVR-, Governor- oder Wechselrichterregler. |
| `SynGen9OrderVBR_PQLoad` | EMT-Sammlung | **Diagnose mit PQ-Lasten**. Die drei VBR-Maschinen 9. Ordnung starten am berechneten Arbeitspunkt. Bei 50 µs Schrittweite erreicht die PQ-Korrektur nach 27,05 ms die Iterationsgrenze. Das Notebook zeigt die Abweichungen und markiert die Grenze. | `SynchronGeneratorVBR` + `PQLoad`. **Parametriert:** vollständiges DPSim-VBR-Modell mit ePowerSim-Maschinenparametern; mechanische Anfangsleistung enthält Stator-Kupferverluste. Erregung/mechanische Eingabe bleiben konstant, keine ePowerSim-AVR/Governor-Regler angeschlossen. Zusätzlich greifen die unten beschriebenen Initialisierungs-/Solverkorrekturen. |
| `SynGen9OrderVBR_RXLoad` | EMT-Sammlung | **Gegenprobe mit Impedanzlasten**. Das Notebook prüft die Spannungen, Drehzahlen und Leistungen gegen den berechneten Arbeitspunkt. Der Standardlauf dauert 20 s. | `SynchronGeneratorVBR` + `RXLoad`. Gleiche Generatorparametrierung wie im PQ-Fall; RX-Zweige werden auf die tatsächliche PF-Busspannung und je Phase ein Drittel der Gesamtleistung eingestellt. Keine externen AVR-/Governor-Regler. |
| `SynGen4OrderVBR_PQLoad` | EMT-Sammlung | **Modellvariante:** 3 vorhandene DPSim-VBR-Maschinen 4. Ordnung und 3 PQ-Lasten, Standardlauf 1 s. Dient der Untersuchung des einfacheren Generators auf denselben Netzdaten. Kein eigener automatischer Papervergleich. | `SynchronGenerator4OrderVBR` + `PQLoad`. **Parametriert**, kein portiertes ePowerSim-Maschinenmodell: Statorwiderstand wird von dieser Klasse nicht modelliert; die nicht angegebene Nullsystemreaktanz wird durch die Streureaktanz angenähert. Keine AVR-/Governor-Regler angeschlossen. |
| `SynGen4OrderNorton_RXLoad` | EMT-Sammlung | **Ungestörter Basisfall:** 3 ePowerSim-Norton-Maschinen 4. Ordnung und 3 RX-Lasten, ohne AVR/Governor, 20 s. Zeigt Spannungsabweichungen zum Paper-Arbeitspunkt, Rotorfrequenzen und Leistungen. Keine automatische Kurvenvalidierung gegen ePowerSim/RTDS. | `SynchronGenerator4OrderEPowerSim` + `RXLoad`; offener zusätzlicher `SeriesSwitch` ohne Schalt-Ereignis. Generator **neu portiert** aus `SM_2axis_cb_v6`: vier Maschinenzustände, algebraischer dq-Stator mit Rs und D, abc-/Norton-Anbindung und implizite Trapezintegration. Eingänge `vf`/`tau_m` bleiben konstant; keine ePowerSim-AVR-/Governor-Portierung. |
| `SynGen4OrderNorton_RXLoad_LoadStep` | EMT-Sammlung | **Lastsprungstudie:** derselbe Norton/RX-Aufbau, zusätzlich ein Widerstand mit 9 MW Nennleistung an Bus 5 von 10 bis 10,5 s. Zeigt Spannungs-, Rotorfrequenz- und Leistungsantwort. Angelehnt an das Lastpuls-Szenario der Referenz; Ereigniszeit verschoben. Keine quantitative Reproduktion der Paper-Zeitkurven. | `SynchronGenerator4OrderEPowerSim` + `RXLoad` + `SeriesSwitch`. Derselbe **neu portierte** Generator; keine zusätzlichen Generatorregler. Der Lastpuls ist eine Example-Anpassung mit geschaltetem Widerstand und verschobener Ereigniszeit. |
| `SynGen4OrderNorton_GFLLoad_LoadStep` | EMT-Sammlung | Drei Norton-Maschinen und drei GFL-Verbraucher mit dem Lastpuls an Bus 5. Der Standardlauf dauert 20 s bei 50 µs Schrittweite. | `SynchronGenerator4OrderEPowerSim` + `GFL` + `SeriesSwitch`. Generator **neu portiert**. `GFL` verwendet vorhandene `Signal::PLL` und `Signal::PowerControllerVSI` (P/Q- und Stromregelung), expliziten Rf/Lf/Cf-Filter ohne Rc. **Parametriert** als Last durch negative P/Q-Sollwerte; Filter-/Reglerwerte aus `IEEE9EPowerSim::Converter` sind eigene Annahmen, keine Reglerübernahme aus dem ePowerSim-Paper. |
| `GFM_GFLLoad_LoadStep` | EMT-Sammlung | **Vollständiger Wechselrichterfall:** 3 GFM-Quellen und 3 GFL-Verbraucher mit demselben Widerstandspuls. GFM-Modell: `VSIVoltageControlVCO` mit fester Frequenz; Reglerparameter sind angenommen. Auswertung von Spannungen, PLL-Frequenzen und Leistungen. ePowerSim liefert Netz und Arbeitspunkt, keine passende Regler-Zeitkurve für diese Erweiterung. | `VSIVoltageControlVCO` + `GFL` + `SeriesSwitch`. GFM-Regler: `Signal::VCO` und `Signal::VoltageControllerVSI` mit Spannungs-/Strom-PI; GFL-Regler: `Signal::PLL` und `Signal::PowerControllerVSI`. Vorhandene Klassen **parametriert**, keine Paper-Reglerportierung. Feste GFM-Frequenz; keine VSG-Schwinggleichung. GFM-PI-Anfangszustände werden aus dem PF-Filterarbeitspunkt vorbesetzt; eigene Regler-/Filterannahmen. |

Die drei Lastpulsfälle verwenden einen **geschalteten Widerstand**, keine spannungsunabhängige zusätzliche 9-MW-PQ-Last. Seine tatsächliche Leistung hängt von der Busspannung ab.

## Kenyon et al. (2021)

Paper: [Open-Source PSCAD Grid-Following and Grid-Forming Inverters and A Benchmark for Zero-Inertia Power System Simulations](https://vivo.colorado.edu/display/pubid_319847), KPEC 2021; DOI [10.1109/KPEC51835.2021.9446243](https://doi.org/10.1109/KPEC51835.2021.9446243).

Basis sind Fig. 3, Tabelle III und das zugehörige PSCAD-Projekt `9_Bus_Zero_Inertia.pscx` aus dem [PyPSCAD-Modellarchiv](https://github.com/NatLabRockies/PyPSCAD/tree/main/GFM-GFL%20Models). Das Netz hat 230-kV-Übertragungsebene und 60 Hz; GFM an Bus 1/3, GFL an Bus 2. Die SSN-Fälle verwenden DPSim-Regler; der separate RX/PQ-Transferfall verwendet die nachimplementierten Kenyon-Regler mit ihren Anlaufsequenzen.

| Beispiel | Dateien | Was wird geprüft oder untersucht? | Genaue Modelle, Regler und Anpassungen |
|---|---|---|---|
| `SSN_2GFM_1GFL_PQLoad_or_RXLoad` | EMT-Sammlung mit den Varianten `_RX` und `_PQ_LoadStep` | **PF-/EMT-Diagnose mit DPSim-Reglern:** 2 `SSN_GFM`, 1 `AvVoltSourceInverterStateSpace`, 3 PQ- oder RX-Lasten. Zeigt Arbeitspunkt, Spannungen, Leistungen, Frequenzen und Iterationsgrenzen. C++ erlaubt außerdem einen PQ-Lastsprung und Isolationsproben. Kenyon ist Netz-/Arbeitspunktreferenz; es ist keine identische Nachbildung seiner Wechselrichterregler. | 2 × `SSN_GFM`, 1 × `AvVoltSourceInverterStateSpace`, dazu `PQLoad` oder `RXLoad`. SSN-Reglerstrukturen nach **Gao/Yazdani**, nicht Kenyons PSCAD-Regler. **Angepasst:** Skalierung auf Kenyon-Spannungs-/Leistungsbasen, P/Q-Sollwerte um Rc-Verluste korrigiert; GFM mit erhöhter Dämpfung, abgeschaltetem Grid-Current-Feedforward und proportionalem Q-V-Droop. Optional `VoltageSource` statt Wechselrichter für Isolationsproben. |
| `2GFM_1GFL_RXLoad_to_PQLoad` | EMT-Sammlung mit der Variante `_cold_PQ` und [Schrittweitenstudie](../../../scripts/run_ieee9_2gfm_1gfl_rxload_to_pqload.sh) | **Regler-/Anlauf-/Lastmodell-Diagnose mit Kenyon-Reglern:** `InverterKenyon2021` an allen drei Quellen. Standard: RX-Anlauf, Prüfung des eingeschwungenen Zustands, anschließend zwei aus demselben Zustand verzweigte RX-/PQ-Läufe mit kleiner Spannungsanregung. Alternative: direkter PQ-Anlauf. Das Skript variiert auch die Schrittweite. Erkennt u. a. PQ-Iterationsgrenzen; kein automatischer Fehlervergleich mit einer vollständigen PSCAD-Referenzzeitreihe. | 3 × `InverterKenyon2021` mit Varianten `GridForming1`, `GridFollowing`, `GridForming3`; `RXLoad`, `PQLoad`, `Switch`. Wechselrichter **neu portiert** aus dem Kenyon-PSCAD-Projekt, einschließlich seiner drei Reglerkonfigurationen, LCL-Filter, Begrenzungen und Anlauf-/Freigabesequenzen. Keine Umrüstung von `SSN_GFM`. Die RX/PQ-Verzweigung und kleine Spannungsanregung gehören zum zusätzlichen Diagnoseversuch. |

Bei einer gemeinsamen Simulation der beiden ungestörten SSN-Fälle prüft das Notebook, dass PQ und RX denselben Leistungsfluss und dieselben Zeitparameter verwenden. Die Wechselrichter im Transferfall verwenden Kenyons Regler. Der Transfer und der PQ-Kaltstart setzen ein POSIX-System mit `fork()` voraus.

## Bisseling et al. (2024)

Paper: [EMT Simulation of an IEEE 9-Bus Benchmark-Model Adapted to European Transmission Grid Standards with 100% Inverter-Based Resources](https://publikationen.bibliothek.kit.edu/1000180283), WIW 2024; DOI [10.1049/icp.2024.3847](https://doi.org/10.1049/icp.2024.3847).

| Beispiel | Dateien | Was wird geprüft oder untersucht? | Genaue Modelle, Regler und Anpassungen |
|---|---|---|---|
| `PF_IEEE9_GFM_GFL_ConstZLoad` | [Notebook](PF_IEEE9_GFM_GFL_ConstZLoad.ipynb), [C++](../../../dpsim/examples/cxx/Circuits/PF_IEEE9_GFM_GFL_ConstZLoad.cpp) | **Statischer Paper-Arbeitspunktvergleich:** 1 GFM-Slack, 2 GFL-PQ-Einspeisungen, 3 konstante Impedanzlasten; 400-kV-Netzebene, 50 Hz. Vergleicht Busspannungen, Winkel und P/Q mit Tabelle 1. Leitungseigenschaften und Lastreferenzspannungen sind teilweise vorläufig; kein pauschaler Toleranztest gegen Tabelle 1. Es werden keine EMT-Regler oder Fehlerfälle aus dem Paper simuliert. | `SP::Ph1::NetworkInjection` als GFM-Slack, `SP::Ph1::Load` als GFL-PQ-Einspeisung, `SP::Ph1::Shunt` als Last sowie `PiLine`/`Transformer`. **Parametriert** aus Bisseling-Netzdaten; lokale Unterklasse `BisselingPowerFlow` von `PFSolverPowerPolar` setzt Startwinkel. Keine Nachbildung des Synchronverter-Reglers aus dem Paper; Leitungsdaten teilweise CIGRE-Ersatz, Magnetisierungszweige ausgelassen. |

## DPSim- und RTDS-Netzfälle

Diese Fälle verwenden `CPS::CIM::Examples::Grids::IEEE9::ScenarioConfig`: 230-kV-Netzebene, ursprünglich 60 Hz. Die vorhandenen Notebook-Kommentare nennen RTDS-Daten. Eine konkrete externe Publikation oder vollständige RTDS-Referenzzeitreihe für dieses Netz ist dort nicht eindeutig hinterlegt. Davon unabhängig sind die SSN-Regler des Mischfalls auf Gao/Yazdani zurückgeführt, wie oben beschrieben.

| Beispiel | Dateien | Was wird geprüft oder untersucht? | Genaue Modelle, Regler und Anpassungen |
|---|---|---|---|
| `IEEE9_SynGen4OrderVBR_AVR_Governor_RXLoad_SP_DP_EMT` | [Notebook](IEEE9_SynGen4OrderVBR_AVR_Governor_RXLoad_SP_DP_EMT.ipynb); C++: [SP](../../../dpsim/examples/cxx/Circuits/SP_Ph1_IEEE9_SynGen4OrderVBR_AVR_Governor_RXLoad.cpp), [DP](../../../dpsim/examples/cxx/Circuits/DP_Ph1_IEEE9_SynGen4OrderVBR_AVR_Governor_RXLoad.cpp), [EMT](../../../dpsim/examples/cxx/Circuits/EMT_Ph3_IEEE9_Validation_Cases.cpp) | **Interner Domänenvergleich:** je 3 VBR-Maschinen 4. Ordnung mit AVR/Governor und 3 R/L-Lasten. Vergleicht Spannungen, Rotorzustände und Ströme zwischen SP, DP und EMT. Automatisches Kriterium: mittlere Spannungsbeträge an Bus 5/6/8 stimmen zwischen den Domänen bis auf 2 % überein. Kein externer Paper-Kurvenvergleich. | `SP::Ph1::SynchronGenerator4OrderVBR`, `DP::Ph1::SynchronGenerator4OrderVBR`, `EMT::Ph3::SynchronGenerator4OrderVBR`; jeweils `Signal::ExciterDC1Simp` und `Signal::TurbineGovernorType1`. Lasten: `SP::Ph1::Load` mit R/L-Unterkomponenten, sonst `DP::Ph1::RXLoad`/`EMT::Ph3::RXLoad`. Vorhandene Klassen **parametriert** aus `IEEE9::ScenarioConfig`; AVR-Sättigung umgerechnet, Governor-Parameter auf DPSim abgebildet (T4 = T5 = 1). Keine Reglerübernahme aus ePowerSim/Kenyon/Bisseling. |
| `SynGen4OrderVBR_AVR_Governor_SSN_GFM_GFL_RXLoad` | EMT-Sammlung | Ein Synchrongenerator mit AVR/Governor, ein SSN-GFM, ein SSN-GFL und drei RX-Lasten. Über die Kommandozeile lassen sich Dämpfung und virtueller Widerstand variieren. | `SynchronGenerator4OrderVBR` mit `Signal::ExciterDC1Simp`/`Signal::TurbineGovernorType1`; `SSN_GFM`; `AvVoltSourceInverterStateSpace`; `RXLoad`. Gegenüber dem Drei-Maschinen-Fall sind Generator 2/3 durch Wechselrichter ersetzt. SSN-Reglerbasis **Gao/Yazdani**, mit eigenem Stiff-Grid-Tuning: Q-V-Droop, deaktiviertem Grid-Current-Feedforward, erhöhter Dämpfung und optionalem virtuellen Widerstand; GFL-PLL-/PI-Parameter sind über Optionen variierbar. |

### Reglervergleich im Mischfall

Mit dem oben definierten `exe` lassen sich die Varianten des Mischfalls getrennt aufzeichnen. Die ersten drei Läufe variieren die Dämpfung. Der vierte Lauf ergänzt einen virtuellen Widerstand bei geringer Dämpfung. Für die Auswertung stehen `GEN2.p_inst` und `GEN2.omega` in den CSV-Dateien zur Verfügung.

```bash
mixed=EMT_Ph3_IEEE9_SynGen4OrderVBR_AVR_Governor_SSN_GFM_GFL_RXLoad
for damping in 3e5 1e6 3e6; do
    "$exe" --case "$mixed" -n "mixed_$damping" --option "gfm_d=$damping"
done
"$exe" --case "$mixed" -n mixed_3e5_rv8 --option gfm_d=3e5 --option gfm_rv=8
```

## Ergänzende Komponentenfälle außerhalb des IEEE9-Netzes

| Beispiel | Dateien | Prüfzweck und Referenz | Genaue Modelle, Regler und Anpassungen |
|---|---|---|---|
| `EMT_Ph3_SynchronGenerator4OrderEPowerSim` | **Kein Notebook**, [C++](../../../dpsim/examples/cxx/Components/EMT_Ph3_SynchronGenerator4OrderEPowerSim.cpp) | Vier unabhängige Maschinen an festen symmetrischen Spannungsquellen, mit zeitveränderlichem Drehmoment und Erregung; ein Fall verstärkt Statorverluste, Dämpfung und Shuntanteil. Soll die vier Maschinenzustände, P/Q und Ströme isoliert prüfbar machen. Referenz: ePowerSim-Modell `SM_2axis_cb_v6` aus dem oben genannten Softwarestand. Das Programm erzeugt Vergleichsdaten; ein eigenständiges Python-Referenzprüfskript ist im aktuellen Repository nicht auffindbar. | `SynchronGenerator4OrderEPowerSim` an `VoltageSource`, vier unabhängige Instanzen. Derselbe **neu portierte** Maschinenadapter; `tau_m`/`vf` werden im Test direkt zeitabhängig vorgegeben, keine angeschlossenen AVR-/Governor-Modelle. Im vierten Parametersatz sind Rs, D und Shuntanteil gezielt verstärkt. |
| `EMT_Ph3_PQLoad` | [Notebook](../Components/EMT_Ph3_PQLoad.ipynb), [C++](../../../dpsim/examples/cxx/Circuits/EMT_Ph3_PQLoad.cpp) | Bereits vorhandener Komponentenfall: eine Spannungsquelle und eine PQ-Last. Spannungswechsel 400 → 320 → 440 V sowie P-/Q-Sollwertsprünge. Das Notebook baut den Versuch direkt in Python auf und prüft unabhängig aus abc-Spannungen/-Strömen berechnete Leistung und den erwarteten Strom. Analytische P/Q-/Drehstrombeziehungen als Referenz, kein bestimmtes Paper. | `PQLoad` + `VoltageSource`; im Notebook Python-Klassen `dpsimpy.emt.ph3.PQLoad`/`VoltageSource`. Vorhandenes Lastmodell im Branch; im Versuch werden Spannung und P/Q-Sollwerte geändert. Keine Paper-Regler oder Maschinenregler, analytischer Leistungstest. Die allgemeine Solverkorrektur unten betrifft die iterative Lastkopplung. |

## Details der Modellübernahmen und Änderungen

- **Neue ePowerSim-Maschine:** [`EMT::Ph3::SynchronGenerator4OrderEPowerSim`](../../../dpsim-models/include/dpsim-models/EMT/EMT_Ph3_SynchronGenerator4OrderEPowerSim.h) ist eine eigene Klasse, keine mit Paperreglern ergänzte `SynchronGenerator4OrderVBR`. Vier Zustände (`delta`, `omega`, `ed_prime`, `eq_prime`) und algebraische Statorgleichungen werden an abc-Spannungen und eine Norton-Netzschnittstelle gekoppelt. Die Implementierung berücksichtigt Statorwiderstand und die Dämpfung des Quellmodells; sie ergänzt keine subtransienten oder Statorflusszustände und speist keinen Nullsystemstrom ein. Die implizite Trapezintegration und Korrekturschleife sind die DPSim-Anbindung. Als Quellstand ist ePowerSim-Commit `9e64b72b2fdff2d072a715ed1bdd2bdd06db1586`, Funktion `network_current_SM_2axis_cb_v6!`, angegeben. **Die ePowerSim-Erreger-/Governor-Modelle wurden in diesen Beispielen nicht angeschlossen.**

- **Neue Kenyon-Wechselrichter:** [`EMT::Ph3::InverterKenyon2021`](../../../dpsim-models/include/dpsim-models/EMT/EMT_Ph3_InverterKenyon2021.h) und seine [C++-Implementierung](../../../dpsim-models/src/EMT/EMT_Ph3_InverterKenyon2021.cpp) bilden drei konkrete Konfigurationen des PSCAD-Projekts nach. Enthalten sind GFM-P/f- und Q/U-Regelpfade, Spannungs-/Stromregelung sowie beim GFL PLL- und Leistungs-/Stromregelung; außerdem Begrenzungen, Abtast-/Integrationszustände und Anlauf-/Freigabesequenzen. Die elektrische Seite wird mit DPSim-`ControlledVoltageSource`, `Inductor`, `Capacitor`, `Resistor` und `Switch` aufgebaut. Regler und Netz tauschen Messwerte je EMT-Schritt aus. Dies ist eine eigene C++-Portierung mit DPSim-Kopplung; eine vollständige Gleichwertigkeit mit PSCAD ist durch die vorhandenen Diagnoseversuche allein nicht nachgewiesen.

- **SSN-GFM nach Gao mit Erweiterungen:** [`EMT::Ph3::SSN_GFM`](../../../dpsim-models/include/dpsim-models/EMT/EMT_Ph3_SSN_GFM.h) hat 17 Zustände: virtuelle Maschine/Frequenz und Winkel, Leistungsfilter, Spannungs-/Strom-PI-Regler, Verzögerung und elektrische Filterzustände. Die aktuelle [Implementierung](../../../dpsim-models/src/EMT/EMT_Ph3_SSN_GFM.cpp) verwendet analytische Jacobi-Matrizen. Die Example-Parametrierung `Components::GFM::Ieee9SsnGridForming` folgt laut [Examples.h](../../../dpsim/examples/cxx/Examples.h) der Reglerstruktur nach Gao; Filterwerte sind von einem 220-V-/12-kVA-Referenzentwurf auf die Netzbasis skaliert, PI-Verstärkungen aus Bandbreiten berechnet. Für den steifen Netzanschluss sind **Dämpfung erhöht**, **Grid-Current-Feedforward deaktiviert**, **proportionaler Q-V-Droop statt integralem Erregungspfad aktiv** und **aktive Dämpfung auf null gesetzt**. Der gemischte SynGen/GFM/GFL-Fall untersucht zusätzlich einen **virtuellen Widerstand** über `gfm_rv` (Standard null). Die Kenyon-SSN-Fälle skalieren diese Einstellungen weiter auf ihre eigenen Spannungs-/Leistungsbasen. Damit handelt es sich um angepasste Regler auf Paperbasis, nicht um unverändert übernommene Paperparameter.

- **Zwei unterschiedliche GFL-Implementierungen:** [`EMT::Ph3::AvVoltSourceInverterStateSpace`](../../../dpsim-models/include/dpsim-models/EMT/EMT_Ph3_AvVoltSourceInverterStateSpace.h) ist das 14-zuständige SSN-Modell mit integrierter PLL, P/Q-PI-Regelung, Strom-PI-Regelung und LC-Filter mit Rc; die Reglerherkunft ist in der Modelldokumentation auf Gao/Yazdani zurückgeführt. Seine `Components::GFL::Ieee9AvVsi`-Werte stammen aus einem auf die BUS3-Basis skalierten 400-V-/10-kVA-Referenzentwurf. [`EMT::Ph3::GFL`](../../../dpsim-models/include/dpsim-models/EMT/EMT_Ph3_GFL.h) ist dagegen ein Composite-Modell mit separaten `Signal::PLL`/`Signal::PowerControllerVSI` und explizitem Rf/Lf/Cf-Filter direkt am PCC, ohne Rc und Anschluss-Transformator. Im vorhandenen Code verwendet die PLL die Nominalfrequenz statt der Leistungsfilter-Grenzfrequenz. In den ePowerSim-Lastfällen werden diese Regler mit eigenen Parametern als Verbraucher betrieben; es werden keine ePowerSim- oder Kenyon-Regler auf diese Klasse aufgesetzt.

- **GFM mit festem VCO:** [`EMT::Ph3::VSIVoltageControlVCO`](../../../dpsim-models/include/dpsim-models/EMT/EMT_Ph3_VSIVoltageControlVCO.h) verwendet `Signal::VCO` und `Signal::VoltageControllerVSI`. Im Beispiel sind Spannungs-/Stromregelung aktiv und VCO-Frequenz sowie Spannungsreferenz vorgegeben; die internen PI-Anfangszustände werden aus dem PF-Filterarbeitspunkt bestimmt. Die optionale interne Anschluss-Transformatorstufe ist abgeschaltet. Das ist eine andere Reglerstruktur als der VSG-basierte `SSN_GFM`; die drei Netztransformatoren bleiben eigenständige Netzkomponenten.

- **Vorhandene SynGen-Regler im SP/DP/EMT- und Mischfall:** `Signal::ExciterDC1Simp` und `Signal::TurbineGovernorType1` werden über `addExciter()`/`addGovernor()` an die VBR-Maschinen angeschlossen. Die Parameter kommen aus `IEEE9::ScenarioConfig`; AVR-Sättigungsparameter werden umgerechnet und die Governor-Zeitkonstanten auf die DPSim-Schnittstelle abgebildet. Es sind vorhandene DPSim-Reglerklassen, keine hier neu portierten Regler aus dem ePowerSim-, Kenyon- oder Bisseling-Paper.

- **Initialisierungskorrektur für Blindleistungsaufnahme:** In [`Base::SynchronGenerator::initPerUnitStates()`](../../../dpsim-models/src/Base/Base_SynchronGenerator.cpp) wurde der Leistungsfaktorwinkel von `acos(P/abs(S))` auf `atan2(Q,P)` geändert, damit das Vorzeichen von Q erhalten bleibt. Das betrifft hier die vollständigen 9.-Ordnung-VBR-Maschinen. Die reduzierten 4.-Ordnung-VBR-Maschinen haben eine andere Basisklasse. Dies ist eine Korrektur der Initialisierung, kein zusätzlicher Regler.

- **Solverkorrektur für iterative Modelle:** [`MnaSolverDirect::solveWithSystemMatrixRecomputation()`](../../../dpsim/src/MNASolverDirect.cpp) enthält jetzt dieselbe Art Spannung-/Stromkorrektur innerhalb eines Zeitschritts wie der normale Solve-Pfad. Damit können `PQLoad` und der neue iterative Norton-Generator ihre rechte Seite auch bei Matrixneuberechnung korrigieren. `PQLoad` wird über Toleranz und Iterationslimit konfiguriert; diese Solveränderung ist keine neue Lastregelung aus einem Paper.

- **Netzmodelle und Parametrierungen:** Die EMT-Fälle verwenden `EMT::Ph3::PiLine` und `EMT::Ph3::Transformer`, die Phasorfälle die jeweiligen SP-/DP-Klassen. In ePowerSim- und Kenyon-EMT-Fällen sind numerischer Leitungsshunt und Behandlung des nicht angegebenen Magnetisierungszweigs explizit eingestellt. Bisseling verwendet im PF `SP::Ph1::Shunt` für die Impedanzlasten. Die Klasse `NetworkInjection` bzw. ein PQ-/PV-Bus ist dort ein statisches Einspeiseäquivalent; der Synchronverter-Regler aus dem Bisseling-Paper ist nicht implementiert.

## Grenzen des Vergleichs

Ein IEEE9-Fall mit **ePowerSim-Synchrongenerator, GFM und GFL gemeinsam als Quellen** ist aktuell nicht vorhanden. Der vorhandene Mischquellenfall nutzt den DPSim-VBR-Generator mit AVR/Governor und die ältere `IEEE9::ScenarioConfig`-Basis. Die ePowerSim-Varianten kombinieren bisher entweder drei Synchrongeneratoren mit GFL-Verbrauchern oder drei GFM-Quellen mit GFL-Verbrauchern.

Die ePowerSim-, Kenyon-, Bisseling- und vorhandenen RTDS-Netzdaten unterscheiden sich in Parametern, Spannungsebene und teilweise Frequenz. Die Bezeichnung IEEE9 allein macht ihre Arbeitspunkte oder Zeitkurven daher nicht unmittelbar vergleichbar.
