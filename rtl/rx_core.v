// ============================================================================
// rx_core.v  --  CDSP-1 adaptive receive core (one lane), bit-exact with
//                sim/fx.py:core_fx().
//
//   2x2 MIMO butterfly (T/2, NT taps, CMA -> RDE, time-multiplexed X/Y)
//   -> NCO derotation + decision-directed AGC
//   -> block BPS carrier recovery (B=16, 32-symbol blocks, quadrant unwrap)
//      with FLL closed through the NCO
//   -> slicer, differential-quadrant decoding  ->  4 bits / pol / symbol
//
//   Input : one 2-sps sample per polarisation per in_valid (10-bit I/Q).
//   Event pipeline per symbol k (>= 2 clk apart):
//     ev0: MIMO filter X              ; apply loop updates (k%32==0)
//     ev1: MIMO filter Y ; update X   ; NCO+AGC X
//     ev2: update Y      ; NCO+AGC Y  ; BPS accumulate X
//     ev3: BPS accumulate Y ; BPS decision X (block end)
//     ev4: BPS decision Y (block end)
//   Two output engines re-rotate the buffered block and decode (1 sym/clk).
// ============================================================================
module rx_core #(
    parameter NT     = 9,
    parameter ES     = 6,
    parameter US_CMA = 3,
    parameter US_RDE = 6,
    parameter N_CMA  = 8000,
    parameter FLL_G  = 8
) (
    input  wire              clk,
    input  wire              rst,
    input  wire              in_valid,
    input  wire signed [9:0] x0r, x0i, x1r, x1i,
    // MIMO outputs (debug / verification)
    output reg               ym_valid,
    output reg signed [11:0] ymxr, ymxi, ymyr, ymyi,
    // decoded outputs, per polarisation
    output reg               ox_valid,
    output reg        [3:0]  ox_bits,
    output reg signed [11:0] ox_r, ox_i,
    output reg               oy_valid,
    output reg        [3:0]  oy_bits,
    output reg signed [11:0] oy_r, oy_i
);
    `include "gen/qsin_rom.vh"
    `include "gen/bps_rom.vh"
    localparam W2 = 2 * NT;

    // ======================================================== input window
    reg signed [9:0] srr [0:W2-1];       // index i*NT + t, t=0 newest
    reg signed [9:0] sri [0:W2-1];
    reg signed [9:0] wr  [0:W2-1];       // window of current symbol
    reg signed [9:0] wi  [0:W2-1];
    reg signed [9:0] wyr [0:W2-1];       // window copy for Y tap update
    reg signed [9:0] wyi [0:W2-1];
    reg [31:0] ns;                       // samples received
    reg ev0, ev1, ev2, ev3, ev4;
    reg [31:0] k0, k1, k2, k3, k4;       // symbol index carried with events
    reg [31:0] ksym;
    wire [31:0] ns1 = ns + 1;
    wire evt = in_valid && (ns1 >= NT) && (((ns1 - NT) & 1) == 0);
    integer a, b2;
    always @(posedge clk) begin
        if (rst) begin
            ns <= 0; ev0 <= 0; ksym <= 0;
        end else begin
            ev0 <= evt;
            if (in_valid) begin
                ns <= ns1;
                for (a = NT - 1; a > 0; a = a - 1) begin
                    srr[a] <= srr[a-1];       sri[a] <= sri[a-1];
                    srr[NT+a] <= srr[NT+a-1]; sri[NT+a] <= sri[NT+a-1];
                end
                srr[0] <= x0r;  sri[0] <= x0i;
                srr[NT] <= x1r; sri[NT] <= x1i;
                if (evt) begin
                    for (a = 1; a < NT; a = a + 1) begin
                        wr[a] <= srr[a-1];       wi[a] <= sri[a-1];
                        wr[NT+a] <= srr[NT+a-1]; wi[NT+a] <= sri[NT+a-1];
                    end
                    wr[0] <= x0r;  wi[0] <= x0i;
                    wr[NT] <= x1r; wi[NT] <= x1i;
                    k0 <= ksym;
                    ksym <= ksym + 1;
                end
            end
        end
    end
    always @(posedge clk) begin
        if (rst) begin ev1 <= 0; ev2 <= 0; ev3 <= 0; ev4 <= 0; end
        else begin
            ev1 <= ev0; ev2 <= ev1; ev3 <= ev2; ev4 <= ev3;
            k1 <= k0; k2 <= k1; k3 <= k2; k4 <= k3;
        end
    end
    always @(posedge clk) if (ev1) for (a = 0; a < W2; a = a + 1) begin wyr[a] <= wr[a]; wyi[a] <= wi[a]; end

    // ======================================================== MIMO taps
    reg signed [31:0] hr [0:2*W2-1];     // index o*W2 + i*NT + t  (Q24)
    reg signed [31:0] hi [0:2*W2-1];

    // ---- filter (shared X/Y): row = ev1 ? Y : X
    wire frow = ev1;
    reg signed [47:0] facc_r, facc_i;
    reg signed [15:0] h16r, h16i;
    integer t;
    always @* begin
        facc_r = 0; facc_i = 0;
        for (t = 0; t < W2; t = t + 1) begin
            h16r = sat16_32(hr[frow*W2 + t] >>> 11);
            h16i = sat16_32(hi[frow*W2 + t] >>> 11);
            facc_r = facc_r + h16r * wr[t] - h16i * wi[t];
            facc_i = facc_i + h16r * wi[t] + h16i * wr[t];
        end
    end
    wire signed [11:0] f_yr = sat12_48((facc_r + 48'sd4096) >>> 13);
    wire signed [11:0] f_yi = sat12_48((facc_i + 48'sd4096) >>> 13);
    reg signed [11:0] yxr, yxi, yyr, yyi;
    always @(posedge clk) begin
        if (ev0) begin yxr <= f_yr; yxi <= f_yi; end
        if (ev1) begin yyr <= f_yr; yyi <= f_yi; end
        ym_valid <= ev1;
        if (ev1) begin ymxr <= yxr; ymxi <= yxi; ymyr <= f_yr; ymyi <= f_yi; end
    end

    // ---- error + tap update (shared): ev1 -> X (window wr), ev2 -> Y (window wy*)
    wire urow = ev2;
    wire [31:0] ku = ev2 ? k2 : k1;
    wire signed [11:0] uyr = ev2 ? yyr : yxr;
    wire signed [11:0] uyi = ev2 ? yyi : yxi;
    wire signed [24:0] a2 = uyr * uyr + uyi * uyi;
    wire cma = (ku < N_CMA);
    wire signed [24:0] Rsel = cma ? 25'sd54067 :
                              (a2 < 25'sd24576) ? 25'sd8192 :
                              (a2 < 25'sd57344) ? 25'sd40960 : 25'sd73728;
    wire signed [25:0] rd = Rsel - a2 + 26'sd128;
    wire signed [15:0] er = sat16_26(rd >>> 8);
    wire signed [28:0] pyr = uyr * er + (29'sd1 <<< (ES - 1));
    wire signed [28:0] pyi = uyi * er + (29'sd1 <<< (ES - 1));
    wire signed [15:0] e_r = sat16_29(pyr >>> ES);
    wire signed [15:0] e_i = sat16_29(pyi >>> ES);
    reg signed [27:0] gr, gi;
    reg signed [9:0]  ux, uy;
    reg signed [27:0] dr_, di_;
    always @(posedge clk) begin
        if (rst) begin
            for (a = 0; a < 2 * W2; a = a + 1) begin hr[a] <= 0; hi[a] <= 0; end
            hr[0 * W2 + 0 * NT + NT / 2] <= 32'sd1 <<< 24;
            hr[1 * W2 + 1 * NT + NT / 2] <= 32'sd1 <<< 24;
        end else if (ev1 || ev2) begin
            for (a = 0; a < W2; a = a + 1) begin
                ux = ev2 ? wyr[a] : wr[a];
                uy = ev2 ? wyi[a] : wi[a];
                gr = e_r * ux + e_i * uy;
                gi = e_i * ux - e_r * uy;
                if (cma) begin
                    dr_ = (gr + (28'sd1 <<< (US_CMA - 1))) >>> US_CMA;
                    di_ = (gi + (28'sd1 <<< (US_CMA - 1))) >>> US_CMA;
                end else begin
                    dr_ = (gr + (28'sd1 <<< (US_RDE - 1))) >>> US_RDE;
                    di_ = (gi + (28'sd1 <<< (US_RDE - 1))) >>> US_RDE;
                end
                hr[urow*W2 + a] <= sat32(hr[urow*W2 + a] + dr_);
                hi[urow*W2 + a] <= sat32(hi[urow*W2 + a] + di_);
            end
        end
    end

    // ======================================================== NCO + AGC
    reg  [15:0] ph;
    reg  signed [15:0] inc;
    reg  signed [31:0] gacc0, gacc1;
    reg  signed [31:0] slot_d [0:1];
    reg  signed [31:0] slot_g0 [0:1];
    reg  signed [31:0] slot_g1 [0:1];
    // loop update at ev0 of symbols with k%32==0, k>0: apply values of block k/32-2
    wire        lu = ev0 && (k0[4:0] == 5'd0) && (k0 != 0);
    wire        lslot = k0[5];
    wire signed [47:0] dprod = slot_d[lslot] * FLL_G;
    wire signed [47:0] inc_n = inc - (dprod >>> 2);
    always @(posedge clk) begin
        if (rst) begin
            inc <= 0; gacc0 <= 32'sd1 <<< 20; gacc1 <= 32'sd1 <<< 20;
        end else if (lu) begin
            inc   <= sat16_48(inc_n);
            gacc0 <= sat32(gacc0 + slot_g0[lslot]);
            gacc1 <= sat32(gacc1 + slot_g1[lslot]);
        end
    end
    // sin/cos of ph (quarter-wave ROM, half-LSB offset)
    wire [9:0] pa = ph[15:6];
    wire [7:0] pidx = pa[7:0];
    wire signed [11:0] qs0 = qsin_rom(pidx);
    wire signed [11:0] qc0 = qsin_rom(8'd255 - pidx);
    reg  signed [11:0] nc, nsn;
    always @* begin
        case (pa[9:8])
            2'd0: begin nc = qc0;  nsn = qs0;  end
            2'd1: begin nc = -qs0; nsn = qc0;  end
            2'd2: begin nc = -qc0; nsn = -qs0; end
            default: begin nc = qs0; nsn = -qc0; end
        endcase
    end
    wire nsel = ev2;                                   // 0: X at ev1, 1: Y at ev2
    wire signed [11:0] nyr = nsel ? yyr : yxr;
    wire signed [11:0] nyi = nsel ? yyi : yxi;
    wire signed [24:0] trr = nyr * nc + nyi * nsn + 25'sd1024;
    wire signed [24:0] tqi = nyi * nc - nyr * nsn + 25'sd1024;
    wire signed [11:0] t_r = sat12_25(trr >>> 11);
    wire signed [11:0] t_i = sat12_25(tqi >>> 11);
    wire signed [15:0] gsel = sat16_32((nsel ? gacc1 : gacc0) >>> 8);
    wire signed [28:0] grr = t_r * gsel + 29'sd2048;
    wire signed [28:0] gri = t_i * gsel + 29'sd2048;
    reg  signed [11:0] ygxr, ygxi, ygyr, ygyi;
    always @(posedge clk) begin
        if (rst) ph <= 0;
        else begin
            if (ev1) begin ygxr <= sat12_29(grr >>> 12); ygxi <= sat12_29(gri >>> 12); end
            if (ev2) begin
                ygyr <= sat12_29(grr >>> 12); ygyi <= sat12_29(gri >>> 12);
                ph <= ph + inc;
            end
        end
    end

    // ======================================================== BPS accumulate
    // ev2 -> X (ygx*), ev3 -> Y (ygy*)
    wire bsel = ev3;
    wire [31:0] kb = ev3 ? k3 : k2;
    wire signed [11:0] byr = bsel ? ygyr : ygxr;
    wire signed [11:0] byi = bsel ? ygyi : ygxi;
    reg  [20:0] accb [0:31];             // p*16 + b
    reg  [20:0] accf [0:31];             // finished block sums
    reg  [16:0] dsts [0:15];
    reg  signed [23:0] rc;
    reg  signed [11:0] bc, bs;
    reg  signed [24:0] pr_, pi_;
    reg  signed [11:0] rr_, ri_;
    reg  signed [12:0] dr2, di2;
    reg  [26:0] dsq;
    integer bb;
    always @* begin
        for (bb = 0; bb < 16; bb = bb + 1) begin
            rc = bps_rom(bb);
            bc = rc[23:12]; bs = rc[11:0];
            pr_ = byr * bc - byi * bs + 25'sd1024;
            pi_ = byr * bs + byi * bc + 25'sd1024;
            rr_ = sat12_25(pr_ >>> 11);
            ri_ = sat12_25(pi_ >>> 11);
            dr2 = rr_ - slc(rr_);
            di2 = ri_ - slc(ri_);
            dsq = (dr2 * dr2 + di2 * di2 + 27'sd32) >>> 6;
            dsts[bb] = (dsq > 27'd65535) ? 17'd65535 : dsq[16:0];
        end
    end
    // symbol buffers (double-banked per pol)
    reg signed [11:0] bufr [0:127];      // p*64 + bank*32 + j
    reg signed [11:0] bufi [0:127];
    reg dec_x, dec_y;                    // block decision strobes
    reg [31:0] kdx, kdy;
    always @(posedge clk) begin
        if (rst) begin
            for (a = 0; a < 32; a = a + 1) accb[a] <= 0;
            dec_x <= 0; dec_y <= 0;
        end else begin
            dec_x <= 0; dec_y <= 0;
            if (ev2 || ev3) begin
                bufr[bsel*64 + kb[5]*32 + kb[4:0]] <= byr;
                bufi[bsel*64 + kb[5]*32 + kb[4:0]] <= byi;
                for (a = 0; a < 16; a = a + 1) begin
                    if (kb[4:0] == 5'd31) begin
                        accf[bsel*16 + a] <= accb[bsel*16 + a] + dsts[a];
                        accb[bsel*16 + a] <= 0;
                    end else
                        accb[bsel*16 + a] <= accb[bsel*16 + a] + dsts[a];
                end
                if (kb[4:0] == 5'd31) begin
                    if (bsel) begin dec_y <= 1; kdy <= kb; end
                    else      begin dec_x <= 1; kdx <= kb; end
                end
            end
        end
    end

    // ======================================================== BPS decision + unwrap + FLL
    // dec_x (cycle after ev2) and dec_y (cycle after ev3) are never simultaneous
    wire dsel = dec_y;
    reg  [3:0]  best;
    reg  [20:0] bv;
    always @* begin
        best = 0; bv = accf[dsel*16];
        for (bb = 1; bb < 16; bb = bb + 1)
            if (accf[dsel*16 + bb] < bv) begin bv = accf[dsel*16 + bb]; best = bb; end
    end
    reg [3:0] prevb0, prevb1;
    reg [1:0] qq0, qq1;
    reg [5:0] pphi0, pphi1;
    reg signed [7:0] dlt_x;
    wire [3:0] pb  = dsel ? prevb1 : prevb0;
    wire [1:0] qo  = dsel ? qq1 : qq0;
    wire signed [5:0] bdiff = $signed({2'b00, best}) - $signed({2'b00, pb});
    wire [1:0] qn  = (bdiff > 6'sd8) ? qo - 2'd1 : (bdiff < -6'sd8) ? qo + 2'd1 : qo;
    wire [5:0] phi = best + {qn, 4'b0000};
    wire [5:0] pp  = dsel ? pphi1 : pphi0;
    wire [5:0] dd  = phi - pp + 6'd32;
    wire signed [7:0] dlt = $signed({2'b00, dd}) - 8'sd32;
    // engine launch registers
    reg        eng_go_x, eng_go_y;
    reg [3:0]  eb_x, eb_y;
    reg [1:0]  eq_x, eq_y;
    reg        ebank_x, ebank_y;
    reg        eslot_x, eslot_y;
    always @(posedge clk) begin
        if (rst) begin
            prevb0 <= 4'd8; prevb1 <= 4'd8; qq0 <= 0; qq1 <= 0;
            pphi0 <= 6'd8; pphi1 <= 6'd8;
            slot_d[0] <= 0; slot_d[1] <= 0;
            eng_go_x <= 0; eng_go_y <= 0;
        end else begin
            eng_go_x <= 0; eng_go_y <= 0;
            if (dec_x) begin
                prevb0 <= best; qq0 <= qn; pphi0 <= phi; dlt_x <= dlt;
                eng_go_x <= 1; eb_x <= best; eq_x <= qn; ebank_x <= kdx[5]; eslot_x <= kdx[5];
            end
            if (dec_y) begin
                prevb1 <= best; qq1 <= qn; pphi1 <= phi;
                slot_d[kdy[5]] <= dlt_x + dlt;
                eng_go_y <= 1; eb_y <= best; eq_y <= qn; ebank_y <= kdy[5]; eslot_y <= kdy[5];
            end
        end
    end

    // ======================================================== output engines
    wire [3:0] ex_bits, ey_bits;
    wire signed [11:0] ex_r, ex_i, ey_r, ey_i;
    wire ex_v, ey_v, ex_done, ey_done;
    wire signed [31:0] ex_g, ey_g;
    wire [4:0] ex_j, ey_j;
    out_engine ux_eng (.clk(clk), .rst(rst), .go(eng_go_x), .b(eb_x), .q(eq_x),
        .yr(bufr[0*64 + ebank_x*32 + ex_j]), .yi(bufi[0*64 + ebank_x*32 + ex_j]), .j(ex_j),
        .v(ex_v), .bits(ex_bits), .o_r(ex_r), .o_i(ex_i), .done(ex_done), .dg(ex_g));
    out_engine uy_eng (.clk(clk), .rst(rst), .go(eng_go_y), .b(eb_y), .q(eq_y),
        .yr(bufr[1*64 + ebank_y*32 + ey_j]), .yi(bufi[1*64 + ebank_y*32 + ey_j]), .j(ey_j),
        .v(ey_v), .bits(ey_bits), .o_r(ey_r), .o_i(ey_i), .done(ey_done), .dg(ey_g));
    always @(posedge clk) begin
        if (rst) begin
            slot_g0[0] <= 0; slot_g0[1] <= 0; slot_g1[0] <= 0; slot_g1[1] <= 0;
            ox_valid <= 0; oy_valid <= 0;
        end else begin
            ox_valid <= ex_v; ox_bits <= ex_bits; ox_r <= ex_r; ox_i <= ex_i;
            oy_valid <= ey_v; oy_bits <= ey_bits; oy_r <= ey_r; oy_i <= ey_i;
            if (ex_done) slot_g0[eslot_x] <= ex_g;
            if (ey_done) slot_g1[eslot_y] <= ey_g;
        end
    end

    // ======================================================== helpers
    function signed [12:0] slc;            // 16QAM level decision, S = 64
        input signed [11:0] v;
        reg signed [4:0] q;
        begin
            q = v >>> 7;
            if (q < -5'sd2) q = -5'sd2;
            if (q > 5'sd1) q = 5'sd1;
            slc = q * 128 + 64;
        end
    endfunction
    function signed [15:0] sat16_32; input signed [31:0] v;
        begin sat16_32 = (v > 32767) ? 16'sd32767 : (v < -32768) ? -16'sd32768 : v[15:0]; end endfunction
    function signed [15:0] sat16_26; input signed [25:0] v;
        begin sat16_26 = (v > 32767) ? 16'sd32767 : (v < -32768) ? -16'sd32768 : v[15:0]; end endfunction
    function signed [15:0] sat16_29; input signed [28:0] v;
        begin sat16_29 = (v > 32767) ? 16'sd32767 : (v < -32768) ? -16'sd32768 : v[15:0]; end endfunction
    function signed [15:0] sat16_48; input signed [47:0] v;
        begin sat16_48 = (v > 32767) ? 16'sd32767 : (v < -32768) ? -16'sd32768 : v[15:0]; end endfunction
    function signed [11:0] sat12_48; input signed [47:0] v;
        begin sat12_48 = (v > 2047) ? 12'sd2047 : (v < -2048) ? -12'sd2048 : v[11:0]; end endfunction
    function signed [11:0] sat12_25; input signed [24:0] v;
        begin sat12_25 = (v > 2047) ? 12'sd2047 : (v < -2048) ? -12'sd2048 : v[11:0]; end endfunction
    function signed [11:0] sat12_29; input signed [28:0] v;
        begin sat12_29 = (v > 2047) ? 12'sd2047 : (v < -2048) ? -12'sd2048 : v[11:0]; end endfunction
    function signed [31:0] sat32; input signed [32:0] v;
        begin sat32 = (v > 33'sd2147483647) ? 32'sh7fffffff : (v < -33'sd2147483648) ? 32'sh80000000 : v[31:0]; end endfunction
endmodule


// ============================================================================
// out_engine: re-rotates a buffered 32-symbol block by the BPS phase,
// applies the quadrant correction, slices, decodes (differential quadrant)
// and accumulates the decision-directed gain error.
// ============================================================================
module out_engine (
    input  wire              clk, rst, go,
    input  wire [3:0]        b,
    input  wire [1:0]        q,
    input  wire signed [11:0] yr, yi,
    output reg  [4:0]        j,
    output reg               v,
    output reg  [3:0]        bits,
    output reg signed [11:0] o_r, o_i,
    output reg               done,
    output reg signed [31:0] dg
);
    `include "gen/bps_rom.vh"
    reg busy;
    reg [3:0] bl;
    reg [1:0] ql;
    reg [1:0] qprev;
    reg signed [31:0] dacc;
    wire [23:0] rc = bps_rom(bl);
    wire signed [11:0] bc = rc[23:12], bs = rc[11:0];
    wire signed [24:0] pr = yr * bc - yi * bs + 25'sd1024;
    wire signed [24:0] pi = yr * bs + yi * bc + 25'sd1024;
    wire signed [11:0] r0 = s12(pr >>> 11), i0 = s12(pi >>> 11);
    reg  signed [11:0] rr, ri;
    always @* begin
        case (ql)
            2'd0: begin rr = r0;  ri = i0;  end
            2'd1: begin rr = -i0; ri = r0;  end
            2'd2: begin rr = -r0; ri = -i0; end
            default: begin rr = i0; ri = -r0; end
        endcase
    end
    wire signed [12:0] dre = slc(rr), dim = slc(ri);
    reg [1:0] qd;
    reg signed [12:0] u, w;
    always @* begin
        if (dre > 0 && dim > 0)      begin qd = 2'd0; u = dre;  w = dim;  end
        else if (dre < 0 && dim > 0) begin qd = 2'd1; u = dim;  w = -dre; end
        else if (dre < 0 && dim < 0) begin qd = 2'd2; u = -dre; w = -dim; end
        else                         begin qd = 2'd3; u = -dim; w = dre;  end
    end
    wire [1:0] intra = {(w > 100), (u > 100)};
    wire [1:0] step  = qd - qprev;
    wire [1:0] g     = (step == 2'd2) ? 2'd3 : (step == 2'd3) ? 2'd2 : step;   // inverse Gray
    wire signed [31:0] gerr = (rr * dre + ri * dim) - (dre * dre + dim * dim);
    wire signed [31:0] dsum = dacc + gerr;
    always @(posedge clk) begin
        if (rst) begin
            busy <= 0; j <= 0; v <= 0; done <= 0; qprev <= 0; dacc <= 0;
        end else begin
            v <= 0; done <= 0;
            if (go) begin busy <= 1; j <= 0; bl <= b; ql <= q; dacc <= 0; end
            else if (busy) begin
                v <= 1;
                bits <= {g, intra};
                o_r <= rr; o_i <= ri;
                qprev <= qd;
                dacc <= dsum;
                if (j == 5'd31) begin
                    busy <= 0; done <= 1;
                    dg <= -((dsum + 32'sd8) >>> 4);
                end
                j <= j + 1;
            end
        end
    end
    function signed [12:0] slc;
        input signed [11:0] vv;
        reg signed [4:0] qq;
        begin
            qq = vv >>> 7;
            if (qq < -5'sd2) qq = -5'sd2;
            if (qq > 5'sd1) qq = 5'sd1;
            slc = qq * 128 + 64;
        end
    endfunction
    function signed [11:0] s12; input signed [24:0] vv;
        begin s12 = (vv > 2047) ? 12'sd2047 : (vv < -2048) ? -12'sd2048 : vv[11:0]; end endfunction
endmodule
