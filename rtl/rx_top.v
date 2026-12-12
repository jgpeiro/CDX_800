// ============================================================================
// rx_top.v -- CDSP-1 receive DSP lane: 2 x cdc_fde (X, Y) + rx_core
// ============================================================================
module rx_top #(parameter HFILE = "h_coef.hex") (
    input  wire              clk, rst,
    input  wire              adc_valid,
    input  wire signed [7:0] adc_xi, adc_xq, adc_yi, adc_yq,
    input  wire              cfg_we,
    input  wire [9:0]        cfg_addr,
    input  wire [31:0]       cfg_data,
    output wire              ox_valid, oy_valid,
    output wire [3:0]        ox_bits, oy_bits,
    output wire signed [11:0] ox_r, ox_i, oy_r, oy_i,
    output wire              ym_valid,
    output wire signed [11:0] ymxr, ymxi, ymyr, ymyi
);
    wire vx, vy;
    wire signed [9:0] xr, xi, yr, yi;
    cdc_fde #(.HFILE(HFILE)) ucx (.clk(clk), .rst(rst), .in_valid(adc_valid), .in_i(adc_xi), .in_q(adc_xq),
        .cfg_we(cfg_we), .cfg_addr(cfg_addr), .cfg_data(cfg_data), .out_valid(vx), .out_i(xr), .out_q(xi));
    cdc_fde #(.HFILE(HFILE)) ucy (.clk(clk), .rst(rst), .in_valid(adc_valid), .in_i(adc_yi), .in_q(adc_yq),
        .cfg_we(cfg_we), .cfg_addr(cfg_addr), .cfg_data(cfg_data), .out_valid(vy), .out_i(yr), .out_q(yi));
    rx_core ucore (.clk(clk), .rst(rst), .in_valid(vx), .x0r(xr), .x0i(xi), .x1r(yr), .x1i(yi),
        .ym_valid(ym_valid), .ymxr(ymxr), .ymxi(ymxi), .ymyr(ymyr), .ymyi(ymyi),
        .ox_valid(ox_valid), .ox_bits(ox_bits), .ox_r(ox_r), .ox_i(ox_i),
        .oy_valid(oy_valid), .oy_bits(oy_bits), .oy_r(oy_r), .oy_i(oy_i));
endmodule
