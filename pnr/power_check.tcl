set PL /opt/orfs/flow/platforms/ihp-sg13g2
read_lef $PL/lef/sg13g2_tech.lef
read_lef $PL/lef/sg13g2_stdcell.lef
read_liberty $PL/lib/sg13g2_stdcell_typ_1p20V_25C.lib
read_db test/5_route.odb
create_clock -name clk -period 10 [get_ports clk]
set_propagated_clock [all_clocks]
source $PL/setRC.tcl
estimate_parasitics -global_routing
set_power_activity -global -activity 0.1 -duty 0.5
report_power
report_design_area
