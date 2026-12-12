# ============================================================================
# CDSP-1 rx_core physical implementation, IHP SG13G2 (130 nm BiCMOS, open PDK)
# OpenROAD script flow (floorplan -> PDN -> place -> CTS -> route -> signoff)
#   env: NETLIST TOP PERIOD UTIL OUT
# ============================================================================
set PL /opt/orfs/flow/platforms/ihp-sg13g2
set OUT $::env(OUT)
set ::env(MIN_ROUTING_LAYER) Metal2
set ::env(MAX_ROUTING_LAYER) Metal5
set_thread_count 2

read_lef $PL/lef/sg13g2_tech.lef
read_lef $PL/lef/sg13g2_stdcell.lef
read_liberty $PL/lib/sg13g2_stdcell_typ_1p20V_25C.lib
read_verilog $::env(NETLIST)
link_design $::env(TOP)

set period $::env(PERIOD)
create_clock -name clk -period $period [get_ports clk]
set_clock_uncertainty 0.15 [all_clocks]
set non_clk [delete_from_list [all_inputs] [get_ports clk]]
set_input_delay  [expr 0.2 * $period] -clock clk $non_clk
set_output_delay [expr 0.2 * $period] -clock clk [all_outputs]
set_driving_cell -lib_cell sg13g2_buf_4 -pin X $non_clk
set_load 0.01 [all_outputs]
source $PL/setRC.tcl
set_dont_use {sg13g2_lgcp_1 sg13g2_sighold sg13g2_slgcp_1 sg13g2_dfrbp_2}

# ---------------------------------------------------------------- floorplan
initialize_floorplan -utilization $::env(UTIL) -aspect_ratio 1.0 -core_space 17.5 -site CoreSite
source $PL/make_tracks.tcl
source $PL/global_connect.tcl
global_connect
cut_rows
place_pins -hor_layers Metal3 -ver_layers Metal2
source $PL/pdn.tcl
pdngen
report_design_area
write_db $OUT/1_floorplan.odb

# ---------------------------------------------------------------- placement
global_placement -density [expr min(0.85, $::env(UTIL) / 100.0 + 0.20)] -pad_left 1 -pad_right 1
estimate_parasitics -placement
repair_design -max_wire_length 400
detailed_placement
write_db $OUT/2_place.odb
report_checks -path_delay max -format full_clock_expanded -digits 3 > $OUT/timing_place.rpt

# ---------------------------------------------------------------- CTS
clock_tree_synthesis -buf_list {sg13g2_buf_2 sg13g2_buf_4 sg13g2_buf_8} -root_buf sg13g2_buf_16 -sink_clustering_enable
set_propagated_clock [all_clocks]
estimate_parasitics -placement
repair_timing -setup -setup_margin 0.0
repair_timing -hold -hold_margin 0.05
detailed_placement
check_placement
write_db $OUT/3_cts.odb

# ---------------------------------------------------------------- global route
source $PL/fastroute.tcl
set_routing_layers -clock Metal2-Metal5
global_route -congestion_iterations 40 -allow_congestion
estimate_parasitics -global_routing
repair_timing -setup
write_db $OUT/4_grt.odb

# ---------------------------------------------------------------- fill + detailed route
filler_placement {sg13g2_fill_1 sg13g2_fill_2 sg13g2_decap_4 sg13g2_decap_8}
detailed_route -bottom_routing_layer Metal2 -top_routing_layer Metal5 \
    -output_drc $OUT/drt_drc.rpt -droute_end_iter 24 -verbose 1
write_db $OUT/5_route.odb
write_def $OUT/rx_core.def
write_verilog $OUT/rx_core_final.v

# ---------------------------------------------------------------- signoff reports
estimate_parasitics -global_routing
report_checks -path_delay max -format full_clock_expanded -digits 3 > $OUT/timing_setup.rpt
report_checks -path_delay min -digits 3 > $OUT/timing_hold.rpt
report_tns > $OUT/tns.rpt
report_wns >> $OUT/tns.rpt
report_worst_slack -max >> $OUT/tns.rpt
report_worst_slack -min >> $OUT/tns.rpt
set_power_activity -global -activity 0.1 -duty 0.5
report_power > $OUT/power.rpt
report_design_area
report_cell_usage
puts "FLOW DONE"
