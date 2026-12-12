function [23:0] bps_rom;
  input [3:0] b;
  begin
    case (b)
      4'd0: bps_rom = 24'h5a7a59;
      4'd1: bps_rom = 24'h62eaed;
      4'd2: bps_rom = 24'h6a6b8f;
      4'd3: bps_rom = 24'h70dc3b;
      4'd4: bps_rom = 24'h763cf1;
      4'd5: bps_rom = 24'h7a7dae;
      4'd6: bps_rom = 24'h7d8e71;
      4'd7: bps_rom = 24'h7f5f37;
      4'd8: bps_rom = 24'h7ff000;
      4'd9: bps_rom = 24'h7f50c9;
      4'd10: bps_rom = 24'h7d818f;
      4'd11: bps_rom = 24'h7a7252;
      4'd12: bps_rom = 24'h76330f;
      4'd13: bps_rom = 24'h70d3c5;
      4'd14: bps_rom = 24'h6a6471;
      4'd15: bps_rom = 24'h62e513;
      default: bps_rom = 24'd0;
    endcase
  end
endfunction
