#include "Vrx_top.h"
#include "verilated.h"
#include <cstdio>
#include <cstdlib>
#include <vector>
static int sx(int v, int b) { return (v << (32 - b)) >> (32 - b); }
int main(int argc, char** argv) {
    Verilated::commandArgs(argc, argv);
    FILE* fi = fopen(argv[1], "r"); FILE* fo = fopen(argv[2], "w");
    std::vector<int> v; int a;
    while (fscanf(fi, "%d", &a) == 1) v.push_back(a);
    size_t ns = v.size() / 4;
    Vrx_top* m = new Vrx_top;
    m->clk = 0; m->rst = 1; m->adc_valid = 0; m->cfg_we = 0;
    for (int i = 0; i < 4; i++) { m->clk = 1; m->eval(); m->clk = 0; m->eval(); }
    m->rst = 0;
    size_t idx = 0; long cyc = 0;
    while (true) {
        bool val = (idx < ns) && (cyc & 1);
        m->adc_valid = val;
        if (val) { m->adc_xi = v[4*idx]; m->adc_xq = v[4*idx+1]; m->adc_yi = v[4*idx+2]; m->adc_yq = v[4*idx+3]; idx++; }
        m->clk = 1; m->eval();
        if (m->ox_valid) fprintf(fo, "X %d %d %d\n", m->ox_bits, sx(m->ox_r,12), sx(m->ox_i,12));
        if (m->oy_valid) fprintf(fo, "Y %d %d %d\n", m->oy_bits, sx(m->oy_r,12), sx(m->oy_i,12));
        m->clk = 0; m->eval();
        cyc++;
        if (idx >= ns && cyc > (long)ns * 2 + 60000) break;
    }
    fprintf(stderr, "cycles %ld\n", cyc);
    fclose(fo); delete m; return 0;
}
