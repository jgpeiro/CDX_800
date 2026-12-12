// ============================================================================
// cdc_fde.v  --  Static frequency-domain equaliser (CD compensation + RRC
//                matched filter), overlap-save, N=1024, 50 % overlap.
//                One polarisation.  Bit-exact with sim/fx.py:cdc_fx().
//
//   in  : 8-bit signed ADC codes (I/Q), in_valid (<= 1 sample / 2 clk avg.)
//   out : 10-bit signed I/Q, out_valid
//
//   Datapath:  input RAM (2048) -> block reader (x<<6) -> R2SDF DIF FFT
//              (natural in / bit-reversed out) -> x H[k] (coef RAM, bit-rev
//              order, Q14) -> R2SDF DIT IFFT (bit-reversed in / natural out)
//              -> keep samples 256..767 -> >>4, sat10
// ============================================================================
module cdc_fde #(
    parameter HFILE = "h_coef.hex"
) (
    input  wire              clk,
    input  wire              rst,
    input  wire              in_valid,
    input  wire signed [7:0] in_i,
    input  wire signed [7:0] in_q,
    // coefficient RAM write port (host programs H for the link CD)
    input  wire              cfg_we,
    input  wire [9:0]        cfg_addr,
    input  wire [31:0]       cfg_data,
    output reg               out_valid,
    output reg signed [9:0]  out_i,
    output reg signed [9:0]  out_q
);
    localparam N = 1024;

    // ---------------------------------------------------------------- input RAM
    reg [15:0] ibuf [0:2047];
    reg [31:0] wp;                    // samples written
    integer z;
    initial for (z = 0; z < 2048; z = z + 1) ibuf[z] = 16'h0;
    always @(posedge clk) begin
        if (rst) wp <= 0;
        else if (in_valid) begin
            ibuf[wp[10:0]] <= {in_i, in_q};
            wp <= wp + 1;
        end
    end

    // ---------------------------------------------------------------- block reader
    reg [31:0] blk;                   // current block index
    reg [10:0] rcnt;                  // 0..1023 position in block
    reg        reading;
    reg        rd_v;
    reg signed [15:0] rd_r, rd_i;
    wire [31:0] need = blk * 512 + 768;
    wire [10:0] raddr = blk[10:0] * 11'd512 - 11'd256 + rcnt;
    always @(posedge clk) begin
        if (rst) begin
            blk <= 0; rcnt <= 0; reading <= 1'b0; rd_v <= 1'b0;
        end else begin
            rd_v <= 1'b0;
            if (!reading) begin
                if (wp >= need) begin reading <= 1'b1; rcnt <= 0; end
            end else begin
                rd_v <= 1'b1;
                rd_r <= {{8{ibuf[raddr][15]}}, ibuf[raddr][15:8]} <<< 6;
                rd_i <= {{8{ibuf[raddr][7]}},  ibuf[raddr][7:0]}  <<< 6;
                if (rcnt == N - 1) begin
                    reading <= 1'b0; blk <= blk + 1;
                end
                rcnt <= rcnt + 1;
            end
        end
    end

    // ---------------------------------------------------------------- forward FFT
    wire        fv   [0:10];
    wire [31:0] fd   [0:10];
    assign fv[0] = rd_v;
    assign fd[0] = {rd_r, rd_i};
    genvar s;
    generate
        for (s = 0; s < 10; s = s + 1) begin : g_fwd
            sdf_dif #(.L(N >> (s + 1)), .STEP(1 << s), .SH(s % 2)) u (
                .clk(clk), .rst(rst), .iv(fv[s]), .id(fd[s]), .ov(fv[s+1]), .od(fd[s+1]));
        end
    endgenerate

    // ---------------------------------------------------------------- x H[k]
    reg [31:0] hram [0:N-1];
    initial $readmemh(HFILE, hram);
    always @(posedge clk) if (cfg_we) hram[cfg_addr] <= cfg_data;
    reg [9:0] hk;
    reg       hv;
    reg [31:0] hd;
    wire signed [15:0] xr = fd[10][31:16], xi = fd[10][15:0];
    wire signed [15:0] hr = hram[hk][31:16], hi = hram[hk][15:0];
    wire signed [33:0] pr = xr * hr - xi * hi + 34'sd8192;
    wire signed [33:0] pi = xr * hi + xi * hr + 34'sd8192;
    always @(posedge clk) begin
        if (rst) begin hk <= 0; hv <= 1'b0; end
        else begin
            hv <= fv[10];
            if (fv[10]) begin
                hk <= hk + 1;
                hd <= {sat16(pr >>> 14), sat16(pi >>> 14)};
            end
        end
    end

    // ---------------------------------------------------------------- inverse FFT
    wire        iv_  [0:10];
    wire [31:0] id_  [0:10];
    assign iv_[0] = hv;
    assign id_[0] = hd;
    generate
        for (s = 0; s < 10; s = s + 1) begin : g_inv
            sdf_dit #(.L(1 << s), .STEP(N >> (s + 1)), .SH(s % 2)) u (
                .clk(clk), .rst(rst), .iv(iv_[s]), .id(id_[s]), .ov(iv_[s+1]), .od(id_[s+1]));
        end
    endgenerate

    // ---------------------------------------------------------------- output select
    reg [9:0] ocnt;
    wire signed [15:0] zr = id_[10][31:16], zi = id_[10][15:0];
    wire signed [16:0] zr_r = zr + 17'sd8, zi_r = zi + 17'sd8;
    always @(posedge clk) begin
        if (rst) begin ocnt <= 0; out_valid <= 1'b0; end
        else begin
            out_valid <= 1'b0;
            if (iv_[10]) begin
                ocnt <= ocnt + 1;
                if (ocnt >= 256 && ocnt < 768) begin
                    out_valid <= 1'b1;
                    out_i <= sat10(zr_r >>> 4);
                    out_q <= sat10(zi_r >>> 4);
                end
            end
        end
    end

    function signed [15:0] sat16;
        input signed [33:0] v;
        begin
            if (v > 34'sd32767) sat16 = 16'sd32767;
            else if (v < -34'sd32768) sat16 = -16'sd32768;
            else sat16 = v[15:0];
        end
    endfunction
    function signed [9:0] sat10;
        input signed [16:0] v;
        begin
            if (v > 17'sd511) sat10 = 10'sd511;
            else if (v < -17'sd512) sat10 = -10'sd512;
            else sat10 = v[9:0];
        end
    endfunction
endmodule


// ============================================================================
// Radix-2 single-path delay-feedback stage, decimation in frequency.
//   first half of each 2L group : store input, emit stored bottom * W
//   second half                 : butterfly with stored top
// ============================================================================
module sdf_dif #(parameter L = 512, parameter STEP = 1, parameter SH = 0) (
    input  wire        clk, rst, iv,
    input  wire [31:0] id,
    output reg         ov,
    output reg  [31:0] od
);
    `include "gen/tw_rom.vh"
    reg [31:0] dl [0:L-1];
    reg [15:0] ptr;            // delay-line pointer (0..L-1)
    reg [15:0] cnt;            // position in 2L group
    reg        filled;
    wire [31:0] dout = dl[ptr];
    wire second = (cnt >= L);
    wire [15:0] j = second ? cnt - L : cnt;
    wire signed [15:0] ar = dout[31:16], ai = dout[15:0];
    wire signed [15:0] br = id[31:16],   bi = id[15:0];
    wire signed [16:0] t_r = ar + br, t_i = ai + bi, d_r = ar - br, d_i = ai - bi;
    wire signed [16:0] t_r2 = SH ? ((t_r + 17'sd1) >>> 1) : t_r;
    wire signed [16:0] t_i2 = SH ? ((t_i + 17'sd1) >>> 1) : t_i;
    wire signed [16:0] d_r2 = SH ? ((d_r + 17'sd1) >>> 1) : d_r;
    wire signed [16:0] d_i2 = SH ? ((d_i + 17'sd1) >>> 1) : d_i;
    // twiddle on the stored bottom value when it is emitted (first half)
    wire [31:0] w = tw_rom(j * STEP);
    wire signed [15:0] wc = w[31:16], ws = w[15:0];
    wire signed [33:0] mr = ar * wc - ai * ws + 34'sd8192;
    wire signed [33:0] mi = ar * ws + ai * wc + 34'sd8192;
    always @(posedge clk) begin
        if (rst) begin
            ptr <= 0; cnt <= 0; filled <= 1'b0; ov <= 1'b0;
        end else begin
            ov <= 1'b0;
            if (iv) begin
                ptr <= (ptr == L - 1) ? 16'd0 : ptr + 1;
                cnt <= (cnt == 2 * L - 1) ? 16'd0 : cnt + 1;
                if (second) begin
                    dl[ptr] <= {s16(d_r2), s16(d_i2)};
                    od <= {s16(t_r2), s16(t_i2)};
                    ov <= 1'b1;
                    filled <= 1'b1;
                end else begin
                    dl[ptr] <= id;
                    od <= {s16w(mr >>> 14), s16w(mi >>> 14)};
                    ov <= filled;
                end
            end
        end
    end
    function [15:0] s16;
        input signed [16:0] v;
        begin
            if (v > 17'sd32767) s16 = 16'h7fff;
            else if (v < -17'sd32768) s16 = 16'h8000;
            else s16 = v[15:0];
        end
    endfunction
    function [15:0] s16w;
        input signed [33:0] v;
        begin
            if (v > 34'sd32767) s16w = 16'h7fff;
            else if (v < -34'sd32768) s16w = 16'h8000;
            else s16w = v[15:0];
        end
    endfunction
endmodule


// ============================================================================
// Radix-2 SDF stage, decimation in time (bit-reversed in, natural out),
// conjugate twiddles (inverse transform).
// ============================================================================
module sdf_dit #(parameter L = 1, parameter STEP = 512, parameter SH = 0) (
    input  wire        clk, rst, iv,
    input  wire [31:0] id,
    output reg         ov,
    output reg  [31:0] od
);
    `include "gen/tw_rom.vh"
    reg [31:0] dl [0:L-1];
    reg [15:0] ptr;
    reg [15:0] cnt;
    reg        filled;
    wire [31:0] dout = dl[ptr];
    wire second = (cnt >= L);
    wire [15:0] j = cnt - L;
    wire [31:0] w = tw_rom(j * STEP);
    wire signed [15:0] wc = w[31:16];
    wire signed [15:0] ws_f = w[15:0];
    wire signed [16:0] ws = -ws_f;                  // conjugate
    wire signed [15:0] ar = dout[31:16], ai = dout[15:0];
    wire signed [15:0] br = id[31:16],   bi = id[15:0];
    wire signed [34:0] mr = br * wc - bi * ws + 35'sd8192;
    wire signed [34:0] mi = br * ws + bi * wc + 35'sd8192;
    wire signed [15:0] pr = s16w(mr >>> 14), pi = s16w(mi >>> 14);
    wire signed [16:0] t_r = ar + pr, t_i = ai + pi, d_r = ar - pr, d_i = ai - pi;
    wire signed [16:0] t_r2 = SH ? ((t_r + 17'sd1) >>> 1) : t_r;
    wire signed [16:0] t_i2 = SH ? ((t_i + 17'sd1) >>> 1) : t_i;
    wire signed [16:0] d_r2 = SH ? ((d_r + 17'sd1) >>> 1) : d_r;
    wire signed [16:0] d_i2 = SH ? ((d_i + 17'sd1) >>> 1) : d_i;
    always @(posedge clk) begin
        if (rst) begin
            ptr <= 0; cnt <= 0; filled <= 1'b0; ov <= 1'b0;
        end else begin
            ov <= 1'b0;
            if (iv) begin
                ptr <= (ptr == L - 1) ? 16'd0 : ptr + 1;
                cnt <= (cnt == 2 * L - 1) ? 16'd0 : cnt + 1;
                if (second) begin
                    dl[ptr] <= {s16(d_r2), s16(d_i2)};
                    od <= {s16(t_r2), s16(t_i2)};
                    ov <= 1'b1;
                    filled <= 1'b1;
                end else begin
                    dl[ptr] <= id;
                    od <= dout;
                    ov <= filled;
                end
            end
        end
    end
    function [15:0] s16;
        input signed [16:0] v;
        begin
            if (v > 17'sd32767) s16 = 16'h7fff;
            else if (v < -17'sd32768) s16 = 16'h8000;
            else s16 = v[15:0];
        end
    endfunction
    function [15:0] s16w;
        input signed [34:0] v;
        begin
            if (v > 35'sd32767) s16w = 16'h7fff;
            else if (v < -35'sd32768) s16w = 16'h8000;
            else s16w = v[15:0];
        end
    endfunction
endmodule
