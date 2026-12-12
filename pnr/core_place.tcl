set PL /opt/orfs/flow/platforms/ihp-sg13g2
set OUT core
set_thread_count 2
read_lef $PL/lef/sg13g2_tech.lef
read_lef $PL/lef/sg13g2_stdcell.lef
read_liberty $PL/lib/sg13g2_stdcell_typ_1p20V_25C.lib
read_verilog rx_core_netlist.v
link_design rx_core
create_clock -name clk -period 20 [get_ports clk]
set non_clk [delete_from_list [all_inputs] [get_ports clk]]
set_input_delay 4 -clock clk $non_clk
set_output_delay 4 -clock clk [all_outputs]
set_load 0.01 [all_outputs]
source $PL/setRC.tcl
initialize_floorplan -utilization 55 -aspect_ratio 1.0 -core_space 17.5 -site CoreSite
source $PL/make_tracks.tcl
source $PL/global_connect.tcl
global_connect
place_pins -hor_layers Metal3 -ver_layers Metal2
source $PL/pdn.tcl
pdngen
report_design_area
global_placement -density 0.65 -skip_initial_place
estimate_parasitics -placement
repair_design -max_wire_length 600
detailed_placement
report_design_area
write_def $OUT/rx_core_placed.def
report_checks -path_delay max -digits 3 > $OUT/timing_place.rpt
report_worst_slack -max
set_power_activity -global -activity 0.1 -duty 0.5
report_power
puts "CORE PLACE DONE"
