#include "Vcdc_fde.h"
#include "verilated.h"
#include <cstdio>
#include <cstdlib>
#include <vector>
int main(int argc, char** argv) {
    Verilated::commandArgs(argc, argv);
    FILE* fi = fopen(argv[1], "r"); FILE* fo = fopen(argv[2], "w");
    int gap = argc > 3 ? atoi(argv[3]) : 0;
    std::vector<int> v; int a;
    while (fscanf(fi, "%d", &a) == 1) v.push_back(a);
    size_t ns = v.size() / 2;
    Vcdc_fde* m = new Vcdc_fde;
    m->clk = 0; m->rst = 1; m->in_valid = 0; m->cfg_we = 0;
    for (int i = 0; i < 4; i++) { m->clk = 1; m->eval(); m->clk = 0; m->eval(); }
    m->rst = 0;
    size_t idx = 0; long cyc = 0; unsigned l = 12345;
    while (true) {
        bool val = false;
        if (idx < ns && (cyc & 1)) { l = l * 1103515245u + 12345u; val = ((l >> 16) % 100) >= (unsigned)gap; }
        m->in_valid = val;
        if (val) { m->in_i = v[2*idx]; m->in_q = v[2*idx+1]; idx++; }
        m->clk = 1; m->eval();
        if (m->out_valid) fprintf(fo, "%d %d\n", (int)(short)(m->out_i << 6) >> 6, (int)(short)(m->out_q << 6) >> 6);
        m->clk = 0; m->eval();
        cyc++;
        if (idx >= ns && cyc > (long)ns * 3 + 50000) break;
    }
    fprintf(stderr, "cycles %ld\n", cyc);
    fclose(fo); delete m; return 0;
}
