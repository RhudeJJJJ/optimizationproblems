set -eu
bash products.sh
gzip -dc M.u64le.gz > M.raw
for j in Pan Plateau3 Zwischenstufe L M1 V M; do ./pack M.raw M-$j.dat "$j.raw" ordinary; done
g++ -O3 -std=c++17 cone.cpp -o cone
./cone 6
python3 endpoint.py
