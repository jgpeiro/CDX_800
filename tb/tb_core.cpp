// Verilator harness: rx_core driven from vector file, outputs dumped to text.
#include "Vrx_core.h"
#include "verilated.h"
#include <cstdio>
#include <cstdlib>
#include <vector>
int main(int argc, char** argv) {
    Verilated::commandArgs(argc, argv);
    const char* fin = argv[1]; const char* fout = argv[2];
    int gap_pct = argc > 3 ? atoi(argv[3]) : 0;
    FILE* fi = fopen(fin, "r"); FILE* fo = fopen(fout, "w");
    std::vector<int> v; int a;
    while (fscanf(fi, "%d", &a) == 1) v.push_back(a);
    size_t ns = v.size() / 4;
    Vrx_core* m = new Vrx_core;
    unsigned lfsr = 0xACE1u;
    m->clk = 0; m->rst = 1; m->in_valid = 0;
    for (int i = 0; i < 4; i++) { m->clk = 1; m->eval(); m->clk = 0; m->eval(); }
    m->rst = 0;
    size_t idx = 0; long cyc = 0; long nout = 0;
    while (idx < ns || cyc < (long)ns * 4 + 2000) {
        bool val = false;
        if (idx < ns) {
            lfsr = lfsr * 1103515245u + 12345u;
            val = ((lfsr >> 16) % 100) >= (unsigned)gap_pct;
        }
        m->in_valid = val;
        if (val) {
            m->x0r = v[4*idx]; m->x0i = v[4*idx+1]; m->x1r = v[4*idx+2]; m->x1i = v[4*idx+3];
            idx++;
        }
        m->clk = 1; m->eval();
        if (m->ym_valid) fprintf(fo, "M %d %d %d %d\n", (int)(short)(m->ymxr<<4)>>4, (int)(short)(m->ymxi<<4)>>4, (int)(short)(m->ymyr<<4)>>4, (int)(short)(m->ymyi<<4)>>4);
        if (m->ox_valid) fprintf(fo, "X %d %d %d\n", m->ox_bits, (int)(short)(m->ox_r<<4)>>4, (int)(short)(m->ox_i<<4)>>4);
        if (m->oy_valid) fprintf(fo, "Y %d %d %d\n", m->oy_bits, (int)(short)(m->oy_r<<4)>>4, (int)(short)(m->oy_i<<4)>>4);
        m->clk = 0; m->eval();
        cyc++;
        if (idx >= ns && cyc > (long)ns * 6 + 4000) break;
    }
    fprintf(stderr, "cycles %ld samples %zu\n", cyc, ns);
    fclose(fo); delete m; return 0;
}
