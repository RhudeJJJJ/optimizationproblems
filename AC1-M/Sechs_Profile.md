# Wo sich der Rückweg lohnt

AC1 · Forschungsnotiz vom 27. Dezember 2026 für Jonas J. Gebendorfer

## Ergebnis und Reichweite

Der beste Punkt der konvexen Hülle der sechs archivierten Profile Pan, Plateau3, Zwischenstufe (Z), L, M1 und V ist eindeutig. Er liegt im Innern der Kante von V nach Z. Der Anteil von Z beträgt etwa 1,7631833264 · 10⁻⁹. Das senkt Q gegenüber V um etwa 4,6480 · 10⁻¹⁹. Die Stelle hängt empfindlich von den verwendeten ganzen Zahlen ab. Die Aussage gilt für die archivierten Vektoren und beliebige reelle konvexe Gewichte. Alle Indizes beginnen bei null.

Der Schluss ist für die Suche wichtig. Ein neuer Zeuge kann die bisherige beste Mischung deutlich verbessern. Ist er hinzugefügt, kann ausgerechnet eine zuvor unterlegene Richtung wieder helfen. Eine lineare Optimierung über die alten Endwerte allein würde dies übersehen.

## Projektion auf eine Kante

Alle Profile haben die gleiche positive Summe S und Länge N. Schreibe B_k(x,y) für den Koeffizienten k der gewöhnlichen linearen Faltung und F(x) für das Maximum der B_k(x,x). Der Faktor 2N/S² bleibt für jede Mischung konstant.

**Lemma.** Seien v,w zwei Profile unter den x_i. Jedem x_i ordne man einen Punkt z_i = (1−t_i)v + t_i w mit 0 ≤ t_i ≤ 1 zu. Für eine Indexmenge J gelte für jedes Paar i,l und jedes k in J

    B_k(x_i,x_l) ≥ B_k(z_i,z_l).

Dann ist für jede konvexe Mischung x mit Gewichten λ_i und z mit denselben Gewichten über den z_i

    F(x) ≥ max_{k in J} B_k(z,z).

Denn die Differenzen der jeweiligen Koeffizienten addieren sich mit den nichtnegativen Gewichten λ_i λ_l. Liegt das Minimum der rechten Seite auf der Kante an einem Punkt, an dem alle übrigen Koeffizienten kleiner oder gleich sind, so ist dieser Punkt auch globaler Minimierer auf der Hülle. Strikte Diagonalvergleiche für jeden Punkt außerhalb der Kante und jeden k in J schließen positive Gewichte dieser Punkte bei Gleichheit aus.

**Anwendung.** Wähle v = V, w = Z, J = {941389, 349872}. In der oben genannten Reihenfolge verwende

    t = (0, 0, 1, 1/10, 9/20, 0).

Die Wahl lässt sich durch die stark unterschiedlichen Reaktionen der zwei Koeffizienten motivieren. Für den Beweis genügen die 42 ganzzahligen Vergleiche in projection.py. Bei jedem k sind 18 strikt und die drei verbleibenden Paare der beiden Kantenpunkte identisch. pack.cpp bildet die gemischten Faltungen durch Multiplikation in Basis 2¹⁴⁴. Die geprüfte Schranke S mal größte Höhe verhindert Überträge.

## Zwei aktive Stellen

In Richtung von V nach Z hat jeder Koeffizient die Form p(t)=a+bt+ct². Für j=941389 ergibt sich

    a = 60319549799642520826349052484408128028
    b = −10582106645755610964012662858
    c = −7141091926655311058866866

und für h=349872

    a = 60319549799642520792198931298838488443
    b = 8786339433260394239799880192
    c = 9041645804976601975074243.

Die erste Funktion fällt streng, die zweite steigt streng. Ihre Reihenfolge wechselt zwischen 0 und 1. Das Maximum der beiden ist daher genau am Schnittpunkt minimal. Mit D=2⁹⁶ und m=139693775129409089086 liegt dieser in [m/D,(m+1)/D]. Für jeden übrigen Koeffizienten auf diesem Intervall gilt

    p(t) ≤ max(p(m/D), p((m+1)/D)) + |c|/(4D²).

Das folgt durch Abziehen der linearen Interpolation. hull.py prüft für alle 1.979.169 anderen Stellen, dass diese Schranke strikt unter dem Wert der fallenden Funktion am rechten Intervallende liegt. Der kritischste weitere Index ist 349916. Die Schranken für Q im Protokoll sind Dezimalausgaben. Alle Vergleiche erfolgen mit ganzen Zahlen.

## Warum der Endpunkt allein täuscht

Auf der Strecke von V zurück nach L ergibt sich mit denselben zwei Indizes der optimale Anteil 4,4761610080 · 10⁻⁹ für L. Der Gewinn gegenüber V liegt nur bei rund 2,475 · 10⁻²⁰. Insbesondere verläuft die Verbesserung von L nach V nicht monoton, obwohl jeder positive Schritt bis einschließlich V den Ausgangswert L unterschreitet. Für Letzteres setze d=V−L. Die Identität

    B_k(L+td,L+td) = (1−t)B_k(L,L) + t B_k(V,V) − t(1−t)B_k(d,d)

liefert die Aussage, da max |B_k(d,d)| kleiner als F(L)−F(V) ist. Die geprüften Zahlen stehen in V.replay. Die Monotonie scheitert bereits an der negativen Ableitung in Rückrichtung von V bei seinem eindeutigen Maximierer.

## Nachrechnung

Im entpackten Verzeichnis mit Linux x86-64, Python 3, GNU C++17 und GMP ohne deaktivierte Assertions ausführen.

    bash products.sh

Der Lauf erzeugt rund 800 MB Roh- und Produktdaten. Er prüft die Massen, die Projektion, die gesamte Kante V–Z und die Vergleichsstrecke V–L. Die optimierten Profile sind keine Aussage zur globalen Optimalität unter allen nichtnegativen Funktionen. Ein weiterer Zeuge außerhalb dieser sechs muss separat verglichen werden.
