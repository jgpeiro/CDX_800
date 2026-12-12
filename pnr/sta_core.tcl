set PL /opt/orfs/flow/platforms/ihp-sg13g2
read_lef $PL/lef/sg13g2_tech.lef
read_lef $PL/lef/sg13g2_stdcell.lef
read_liberty $PL/lib/sg13g2_stdcell_typ_1p20V_25C.lib
read_verilog rx_core_netlist.v
link_design rx_core
create_clock -name clk -period 100 [get_ports clk]
set_input_delay 0 -clock clk [delete_from_list [all_inputs] [get_ports clk]]
set_output_delay 0 -clock clk [all_outputs]
set_load 0.005 [all_outputs]
report_checks -path_delay max -digits 3 -fields {fanout} > core_sta.rpt
report_worst_slack -max
report_design_area
