set -eu
g++ -std=c++17 -O3 pack.cpp -o pack -lgmpxx -lgmp
labels="Pan Plateau3 Zwischenstufe L M1 V"
for i in $labels; do
    gzip -dc "$i.u64le.gz" > "$i.raw"
    for j in $labels; do
        ./pack "$i.raw" "$i-$j.dat" "$j.raw" ordinary
        if [ "$j" = "$i" ]; then break; fi
    done
done
python3 projection.py
python3 hull.py
python3 exactline.py
