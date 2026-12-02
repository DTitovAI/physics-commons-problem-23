#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>

int main(int argc, char** argv) {
    if (argc != 4) return 2;
    const int target = std::stoi(argv[1]), sweeps = std::stoi(argv[3]);
    if (target < 1 || target > 35 || sweeps < 1) return 2;
    std::mt19937_64 rng(std::stoull(argv[2]));
    using Block = std::array<int,4>;
    std::vector<Block> blocks, triples_in_block;
    int triples[11][11][11] = {};
    int next = 0;
    for (int a=0; a<11; ++a)
        for (int b=a+1; b<11; ++b)
            for (int c=b+1; c<11; ++c) triples[a][b][c]=next++;
    for (int a=0; a<11; ++a)
        for (int b=a+1; b<11; ++b)
            for (int c=b+1; c<11; ++c)
                for (int d=c+1; d<11; ++d) {
                    blocks.push_back({a,b,c,d});
                    triples_in_block.push_back({triples[a][b][c],triples[a][b][d],
                                                triples[a][c][d],triples[b][c][d]});
                }
    std::vector<int> order(blocks.size());
    std::iota(order.begin(),order.end(),0);
    int best=10000;
    std::uniform_real_distribution<double> uniform(0,1);
    for (int sweep=0; sweep<sweeps; ++sweep) {
        std::shuffle(order.begin(),order.end(),rng);
        std::vector<int> counts(next,0);
        const auto change = [&](int block, int sign) {
            int delta=0;
            for (const int triple : triples_in_block[block]) {
                delta += sign > 0 ? counts[triple] : 1-counts[triple];
                counts[triple] += sign;
            }
            return delta;
        };
        int cost=0;
        for (int i=0; i<target; ++i) cost += change(order[i],1);
        for (int step=0; step<120000 && cost>0; ++step) {
            const int active = static_cast<int>(rng()%target);
            const int inactive = target+static_cast<int>(rng()%(order.size()-target));
            const int old=order[active], candidate=order[inactive];
            const int remove=change(old,-1), add=change(candidate,1);
            const int delta=remove+add;
            const double temp=1.2*std::exp(-3.9*step/120000);
            if (delta <= 0 || uniform(rng)<std::exp(-delta/temp)) {
                std::swap(order[active],order[inactive]);
                cost += delta;
                if (cost < best) {
                    best=cost;
                    std::cerr << "sweep " << sweep << ", step " << step
                              << ": triple collisions " << cost << '\n';
                }
            } else {
                change(candidate,-1);
                change(old,1);
            }
        }
        if (cost == 0) {
            std::sort(order.begin(),order.begin()+target);
            for (int i=0; i<target; ++i) {
                const auto block=blocks[order[i]];
                std::cout << block[0] << ' ' << block[1] << ' '
                          << block[2] << ' ' << block[3] << '\n';
            }
            return 0;
        }
    }
    return 1;
}
