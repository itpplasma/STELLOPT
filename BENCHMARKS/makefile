#Basic files
  include ../make.inc

# BINARY DIRECTORIES
  LIB_DIR = $(MYHOME)/libstell_dir

# Setup Subdirectories
  BEAMS3D_TEST_DIR = BEAMS3D_TEST
  DIAGNO_TEST_DIR = DIAGNO_TEST
  FIELDLINES_TEST_DIR = FIELDLINES_TEST
  NESCOIL_TEST_DIR = NESCOIL_TEST
  PENTA_TEST_DIR = PENTA_TEST
  STELLOPT_TEST_DIR = STELLOPT_TEST
  THRIFT_TEST_DIR = THRIFT_TEST
  VMEC_TEST_DIR = VMEC_TEST

# We do the following to handle Testing on Large Systems
  MPI_RUN_OPTS_SM ?= $(MPI_RUN_OPTS)
  MPI_RUN_OPTS_MD ?= $(MPI_RUN_OPTS)
  MPI_RUN_OPTS_LG ?= $(MPI_RUN_OPTS)

.PHONY: test_indexing test_vmec test_beams3d_wall test_beams3d_wall_planar test_beams3d_coulomb_log test_beams3d_profile_limits test_beams3d_wall_interior

test_indexing:
	python3 -m unittest discover -s tests -v

test_beams3d_wall:
	$(MPI_COMPILE_FREE) $(FLAGS_R) -I$(LIB_DIR) $(BEAMS3D_TEST_DIR)/test_wall_grazing.f90 $(LIB_DIR)/libstell$(STATIC_EXT) -o $(BEAMS3D_TEST_DIR)/test_wall_grazing.x
	cd $(BEAMS3D_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) ./test_wall_grazing.x

test_beams3d_lcfs_wall:
	$(MPI_COMPILE_FREE) $(FLAGS_R) -I$(LIB_DIR) $(BEAMS3D_TEST_DIR)/test_lcfs_wall.f90 $(LIB_DIR)/libstell$(STATIC_EXT) $(LIB_LINK) -o $(BEAMS3D_TEST_DIR)/test_lcfs_wall.x
	cd $(BEAMS3D_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) ./test_lcfs_wall.x

test_beams3d_wall_planar:
	$(MPI_COMPILE_FREE) $(FLAGS_R) -I$(LIB_DIR) $(BEAMS3D_TEST_DIR)/test_wall_planar.f90 $(LIB_DIR)/libstell$(STATIC_EXT) -o $(BEAMS3D_TEST_DIR)/test_wall_planar.x
	cd $(BEAMS3D_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) ./test_wall_planar.x

test_beams3d_coulomb_log:
	$(MPI_COMPILE_FREE) $(FLAGS_R) -I$(LIB_DIR) $(BEAMS3D_TEST_DIR)/test_coulomb_log_general.f90 $(LIB_DIR)/libstell$(STATIC_EXT) -o $(BEAMS3D_TEST_DIR)/test_coulomb_log_general.x
	cd $(BEAMS3D_TEST_DIR); ./test_coulomb_log_general.x

test_beams3d_profile_limits:
	$(MPI_COMPILE_FREE) $(FLAGS_R) -I$(LIB_DIR) $(BEAMS3D_TEST_DIR)/test_profile_limits.f90 $(LIB_DIR)/libstell$(STATIC_EXT) $(LIB_LINK) -o $(BEAMS3D_TEST_DIR)/test_profile_limits.x
	cd $(BEAMS3D_TEST_DIR); ./test_profile_limits.x

test_beams3d_wall_interior:
	$(MPI_COMPILE_FREE) $(FLAGS_R) -I$(LIB_DIR) $(BEAMS3D_TEST_DIR)/test_wall_interior.f90 $(LIB_DIR)/libstell$(STATIC_EXT) -o $(BEAMS3D_TEST_DIR)/test_wall_interior.x
	cd $(BEAMS3D_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) ./test_wall_interior.x

test_beams3d:
	@echo "Beginning testing of BEAMS3D"
	$(MAKE) test_beams3d_gyroradius
	$(MAKE) test_beams3d_collision_noise
	$(MAKE) test_beams3d_part2gc
	$(MAKE) test_beams3d_readonly_open
	$(MAKE) test_beams3d_grid_open_error
	$(MAKE) test_beams3d_wall
	$(MAKE) test_beams3d_wall_planar
	$(MAKE) test_beams3d_lcfs_wall
	$(MAKE) test_beams3d_coulomb_log
	$(MAKE) test_beams3d_profile_limits
	$(MAKE) test_beams3d_wall_interior
	$(MAKE) test_beams3d_basic
	$(MAKE) test_beams3d_er
	$(MAKE) test_beams3d_loss
	$(MAKE) test_beams3d_event_modes
	$(MAKE) test_beams3d_period
	$(MAKE) test_beams3d_cadence
	$(MAKE) test_beams3d_slow
	$(MAKE) test_beams3d_seed
	$(MAKE) test_beams3d_slowz
	$(MAKE) test_beams3d_slowzr
	$(MAKE) test_beams3d_slowzfo
	@if [ -n "$(ADASDIR)" ]; then \
		if [ -d $(ADASDIR) ]; then \
			$(MAKE) test_beams3d_depo_adas;\
		fi; \
	fi
	$(MAKE) test_beams3d_dist
	$(MAKE) test_beams3d_restart
	$(MAKE) test_beams3d_eqdsk
	$(MAKE) test_beams3d_fusion
	$(MAKE) test_beams3d_multiion
	$(MAKE) test_beams3d_fullorbit
	$(MAKE) test_beams3d_fullorbit_rkh68
	$(MAKE) test_beams3d_birth_phase
	@echo "Tesing of BEAMS3D complete"
	@echo ""

test_diagno:
	@echo "Beginning testing of DIAGNO"
	@cd $(DIAGNO_TEST_DIR); rm -f diagno_bench.* diagno_flux.* diagno_surf.* test_loops_b.* test_loops_j.*; 
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xdiagno -vmec bigtok -bench
	@cd $(DIAGNO_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xdiagno -bench -vmec bigtok
	@cd $(DIAGNO_TEST_DIR); ./compare_bigtok.py
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xdiagno -vmec bigtok_phi1 -bench
	@cd $(DIAGNO_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xdiagno -bench -vmec bigtok_phi1
	@cd $(DIAGNO_TEST_DIR); ./compare_bigtok_phi1.py
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xdiagno -vmec a3tok -bench
	@cd $(DIAGNO_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xdiagno -bench -vmec a3tok
	@cd $(DIAGNO_TEST_DIR); ./compare_a3tok.py
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xdiagno -vmec DIIID_m24n0s99_nfp1 -bench
	@cd $(DIAGNO_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xdiagno -bench -vmec DIIID_m24n0s99_nfp1
	@cd $(DIAGNO_TEST_DIR); ./compare_DIIID_m24n0s99_nfp1.py
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xdiagno -vmec DIIID_m24n0s99_nfp10 -bench
	@cd $(DIAGNO_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xdiagno -bench -vmec DIIID_m24n0s99_nfp10
	@cd $(DIAGNO_TEST_DIR); ./compare_DIIID_m24n0s99_nfp10.py
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xdiagno -vmec DIIID_m20n0s128_nfp1_lasym -bench
	@cd $(DIAGNO_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xdiagno -bench -vmec DIIID_m20n0s128_nfp1_lasym
	@cd $(DIAGNO_TEST_DIR); ./compare_DIIID_m20n0s128_nfp1_lasym.py
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xdiagno -vmec iter -bench
	@cd $(DIAGNO_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xdiagno -bench -vmec iter
	@cd $(DIAGNO_TEST_DIR); ./compare_iter.py
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xdiagno -vmec lhd -bench
	@cd $(DIAGNO_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xdiagno -bench -vmec lhd
	@cd $(DIAGNO_TEST_DIR); ./compare_lhd.py
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xdiagno -vmec hsx -bench
	@cd $(DIAGNO_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xdiagno -bench -vmec hsx
	@cd $(DIAGNO_TEST_DIR); ./compare_hsx.py
	@echo ""

test_fieldlines:
	@echo "Beginning testing of FIELDLINES"
	$(MAKE) test_fieldlines_full
	$(MAKE) test_fieldlines_plasma
	$(MAKE) test_fieldlines_coll
	@echo "Tesing of FIELDLINES complete"
	@echo ""

test_nescoil:
	@echo "Beginning testing of NESCOIL"
	$(MAKE) test_nescoil_tf
	@echo "Tesing of NESCOIL complete"
	@echo ""

test_penta:
	@echo "Beginning testing of PENTA"
	$(MAKE) test_penta_lore
	@echo "Tesing of PENTA complete"
	@echo ""

test_stellopt:
	@echo "Beginning testing of STELLOPT"
	$(MAKE) test_stellopt_lmdif
	$(MAKE) test_stellopt_gade
	$(MAKE) test_stellopt_sa
	$(MAKE) test_stellopt_basic
	$(MAKE) test_stellopt_iota_lmdif
	$(MAKE) test_stellopt_tok_r0_delta
	$(MAKE) test_stellopt_tok_r0_rho
	$(MAKE) test_stellopt_tok_r0_henne
	$(MAKE) test_stellopt_qhs_lmdif
	$(MAKE) test_stellopt_beams3d
	$(MAKE) test_stellopt_recon_tok
	$(MAKE) test_stellopt_vboot_tokamak_bootsj
	$(MAKE) test_stellopt_coil
	$(MAKE) test_stellopt_coil_free
	@if [ $LCOILOPT ]; then\
		echo "----COILOPT OPTION----"; \
		$(MAKE) test_stellopt_coilopt;\
	fi
	@if [ $LGENE ]; then\
		@echo "----GENE OPTION----";\
		$(MAKE) test_stellopt_gene;\
	fi
	@if [ $LREGCOIL ]; then\
		@echo "----REGCOIL OPTION----";\
		$(MAKE) test_stellopt_regcoil;\
	fi
	@if [ $LSFINCS ]; then\
		@echo "----SFINCS OPTION----";\
		$(MAKE) test_stellopt_sfincs;\
	fi
	@if [ $LTERPSICHORE ]; then\
		@echo "----TERPSICHORE OPTION----";\
		$(MAKE) test_stellopt_terpsichore;\
	fi
	@if [ $LTRAVIS ]; then\
		@echo "----TRAVIS OPTION----";\
		$(MAKE) test_stellopt_travis;\
	fi
	@echo "Tesing of STELLOPT complete"
	@echo ""

test_thrift:
	@echo "Beginning testing of THRIFT"
	$(MAKE) test_thrift_analytical
	@echo "Tesing of THRIFT complete"
	@echo ""

test_vmec: 
	@echo "Beginning testing of VMEC2000"
	@cd $(VMEC_TEST_DIR); rm -f jxbout* mercier* threed1*; 
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xvmec2000 input.DSHAPE
	@cd $(VMEC_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xvmec2000 input.DSHAPE
	@cd $(VMEC_TEST_DIR) && ./compare.py --file DSHAPE
	@echo ""
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xvmec2000 input.SOLOVEV
	@cd $(VMEC_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xvmec2000 input.SOLOVEV
	@cd $(VMEC_TEST_DIR) && ./compare.py --file SOLOVEV
	@echo ""
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xvmec2000 input.HELIOTRON
	@cd $(VMEC_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xvmec2000 input.HELIOTRON
	@cd $(VMEC_TEST_DIR) && ./compare.py --file HELIOTRON
	@echo ""
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xvmec2000 input.ATF
	@cd $(VMEC_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xvmec2000 input.ATF
	@cd $(VMEC_TEST_DIR) && ./compare.py --file ATF
	@echo ""
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xvmec2000 input.QAS
	@cd $(VMEC_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xvmec2000 input.QAS
	@cd $(VMEC_TEST_DIR) && ./compare.py --file QAS
	@echo ""
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xvmec2000 input.DIII-D
	@cd $(VMEC_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xvmec2000 input.DIII-D
	@cd $(VMEC_TEST_DIR) && ./compare.py --file DIII-D
	@echo ""
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xvmec2000 input.DIII-D_reset reset=wout_restart.nc
	@cd $(VMEC_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xvmec2000 input.DIII-D_reset reset=wout_restart.nc
	@cd $(VMEC_TEST_DIR) && ./compare.py --file DIII-D_reset
	@echo "Tesing of VMEC2000 complete"

test_beams3d_gyroradius:
	$(MAKE) -C ../BEAMS3D/Release -f ../makebeams3d test_gc2fo FLAGS="$(FLAGS_R) $(MOD1_PATH)" TYPE=release LOCTYPE=Release

test_beams3d_collision_noise:
	$(MAKE) -C ../BEAMS3D/Release -f ../makebeams3d test_collision_noise FLAGS="$(FLAGS_R) $(MOD1_PATH)" TYPE=release LOCTYPE=Release

test_beams3d_part2gc:
	$(MAKE) -C ../BEAMS3D/Release -f ../makebeams3d test_part2gc FLAGS="$(FLAGS_R) $(MOD1_PATH)" TYPE=release LOCTYPE=Release

test_beams3d_readonly_open:
	$(MAKE) -C ../BEAMS3D/Release -f ../makebeams3d test_readonly_open FLAGS="$(FLAGS_R) $(MOD1_PATH)" TYPE=release LOCTYPE=Release

test_beams3d_grid_open_error:
	@cd $(BEAMS3D_TEST_DIR); printf 'not an HDF5 file\n' > badgrid.h5; \
	if $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -continue_grid ORBITS badgrid.h5 > badgrid.log 2>&1; then \
		echo "FAIL: a run on an unreadable grid file ended without an error"; exit 1; fi; \
	if ! grep -q "ERROR OPENING AN HDF5 FILE" badgrid.log || grep -q "Segmentation" badgrid.log; then \
		echo "FAIL: an unreadable grid file was not reported before the run stopped"; exit 1; fi; \
	echo "BEAMS3D unreadable grid file check: PASS"

test_beams3d_birth_phase:
	@cd $(BEAMS3D_TEST_DIR); cp wout_ORBITS.nc wout_BIRTH_PHASE.nc
	@cd $(BEAMS3D_TEST_DIR) && $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec BIRTH_PHASE -plasma -depo -ascot5
	@cd $(BEAMS3D_TEST_DIR) && ./compare.py --file BIRTH_PHASE
	@cd $(BEAMS3D_TEST_DIR); cp input.ORBITS_depo input.ORBITS_depo_birth; cp wout_ORBITS_depo.nc wout_ORBITS_depo_birth.nc
	@cd $(BEAMS3D_TEST_DIR) && $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_depo_birth -plasma -depo -suzuki -ascot5
	@cd $(BEAMS3D_TEST_DIR) && ./compare.py --file ORBITS_depo_birth

test_beams3d_basic:
	@cd $(BEAMS3D_TEST_DIR); rm -f *.h5 *.txt; 
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS -plasma
	@cd $(BEAMS3D_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS -plasma
	@cd $(BEAMS3D_TEST_DIR); ./compare.py --file ORBITS
	@echo ""

test_beams3d_er:
	@cd $(BEAMS3D_TEST_DIR); rm -f *.h5 *.txt; 
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_er -plasma
	@cd $(BEAMS3D_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_er -plasma
	@cd $(BEAMS3D_TEST_DIR); ./compare.py --file ORBITS_er
	@echo ""
	@echo ""

test_beams3d_loss:
	@cd $(BEAMS3D_TEST_DIR); rm -f *.h5 *.txt; 
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_loss -plasma
	@cd $(BEAMS3D_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_loss -plasma
	@cd $(BEAMS3D_TEST_DIR); ./compare.py --file ORBITS_loss
	@echo ""

test_beams3d_event_modes:
	@cd $(BEAMS3D_TEST_DIR); ./check_event_modes.py \
		--executable $(MYHOME)/xbeams3d \
		--launcher "$(MPI_RUN) $(MPI_RUN_OPTS_SM)"
	@echo ""

test_beams3d_slow:
	@cd $(BEAMS3D_TEST_DIR); rm -f *.h5 *.txt; 
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_slow -plasma -collisions
	@cd $(BEAMS3D_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_slow -plasma -collisions
	@cd $(BEAMS3D_TEST_DIR); ./compare.py --file ORBITS_slow
	@cd $(BEAMS3D_TEST_DIR); ln -sf wout_ORBITS.nc wout_ORBITS_thermal.nc
	@cd $(BEAMS3D_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_thermal -plasma -collisions
	@cd $(BEAMS3D_TEST_DIR); ./compare.py --file ORBITS_thermal
	@echo ""

test_beams3d_seed:
	@cd $(BEAMS3D_TEST_DIR); ./check_random_seed.py \
		--executable $(MYHOME)/xbeams3d \
		--launcher "$(MPI_RUN) $(MPI_RUN_OPTS_SM)"
	@echo ""

test_beams3d_period:
	@cd $(BEAMS3D_TEST_DIR); python3 check_period.py \
		--executable $(MYHOME)/xbeams3d \
		--launcher "$(MPI_RUN) $(MPI_RUN_OPTS_SM)"
	@echo ""

test_beams3d_cadence:
	@cd $(BEAMS3D_TEST_DIR); python3 check_output_cadence.py \
		--executable $(MYHOME)/xbeams3d \
		--launcher "$(MPI_RUN) $(MPI_RUN_OPTS_SM)"
	@echo ""

test_beams3d_slowz:
	@cd $(BEAMS3D_TEST_DIR); rm -f *.h5 *.txt;
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_slowz -plasma -collisions
	@cd $(BEAMS3D_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_slowz -plasma -collisions
	@cd $(BEAMS3D_TEST_DIR); ./compare.py --file ORBITS_slowz
	@echo ""

test_beams3d_slowzr:
	@cd $(BEAMS3D_TEST_DIR); rm -f *.h5 *.txt;
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_slowzr -plasma -collisions
	@cd $(BEAMS3D_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_slowzr -plasma -collisions
	@cd $(BEAMS3D_TEST_DIR); ./compare.py --file ORBITS_slowzr
	@echo ""

test_beams3d_slowzfo:
	@cd $(BEAMS3D_TEST_DIR); rm -f *.h5 *.txt;
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_slowzfo -plasma -collisions
	@cd $(BEAMS3D_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_slowzfo -plasma -collisions
	@cd $(BEAMS3D_TEST_DIR); ./compare.py --file ORBITS_slowzfo
	@cd $(BEAMS3D_TEST_DIR); ln -sf wout_ORBITS.nc wout_ORBITS_thermalfo.nc
	@cd $(BEAMS3D_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_thermalfo -plasma -collisions
	@cd $(BEAMS3D_TEST_DIR); ./compare.py --file ORBITS_thermalfo
	@echo ""

test_beams3d_slowz:
	@cd $(BEAMS3D_TEST_DIR); rm -f *.h5 *.txt;
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_slowz -plasma -collisions
	@cd $(BEAMS3D_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_slowz -plasma -collisions
	@cd $(BEAMS3D_TEST_DIR); ./compare.py --file ORBITS_slowz
	@echo ""

test_beams3d_depo:
	@cd $(BEAMS3D_TEST_DIR); rm -f *.h5 *.txt; 
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_depo -plasma -depo -suzuki -nobeamdensity
	@cd $(BEAMS3D_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_depo -plasma -depo -suzuki -nobeamdensity
	@cd $(BEAMS3D_TEST_DIR); ./compare.py --file ORBITS_depo
	@echo ""

test_beams3d_depo_adas:
	@cd $(BEAMS3D_TEST_DIR); rm -f *.h5 *.txt; 
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_depo_adas -plasma -depo -nobeamdensity
	@cd $(BEAMS3D_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_depo_adas -plasma -depo -nobeamdensity
	@cd $(BEAMS3D_TEST_DIR); ./compare.py --file ORBITS_depo_adas
	@echo ""

beams3d_ORBITS.h5:
	$(MAKE) test_beams3d_depo

test_beams3d_restart: beams3d_ORBITS.h5
	@cd $(BEAMS3D_TEST_DIR);
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_restart -plasma -restart beams3d_ORBITS_depo.h5
	@cd $(BEAMS3D_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_restart -plasma -restart beams3d_ORBITS_depo.h5
	@cd $(BEAMS3D_TEST_DIR); ./compare.py --file ORBITS_restart
	@echo ""

test_beams3d_dist:
	@cd $(BEAMS3D_TEST_DIR); rm -f *.h5 *.txt; 
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_dist -plasma -collisions
	@cd $(BEAMS3D_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_dist -plasma -collisions
	@cd $(BEAMS3D_TEST_DIR); ./compare.py --file ORBITS_dist
	@echo ""

test_beams3d_fusion:
	@cd $(BEAMS3D_TEST_DIR); rm -f *.h5 *.txt; 
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_fusion -plasma -fusion -collisions -depo
	@cd $(BEAMS3D_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_fusion -plasma -fusion -collisions -depo
	@cd $(BEAMS3D_TEST_DIR); ./compare.py --file ORBITS_fusion
	@echo ""

test_beams3d_eqdsk:
	@cd $(BEAMS3D_TEST_DIR); rm -f *.h5 *.txt; 
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -eqdsk ORBITS_eqdsk g164723.03059 -depo -suzuki -nobeamdensity
	@cd $(BEAMS3D_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -eqdsk ORBITS_eqdsk g164723.03059 -depo -suzuki -nobeamdensity
	@cd $(BEAMS3D_TEST_DIR); ./compare.py --file ORBITS_eqdsk
	@echo ""

test_beams3d_multiion:
	@cd $(BEAMS3D_TEST_DIR); rm -f *.h5 *.txt; 
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_multiion -plasma -depo -suzuki -nobeamdensity
	@cd $(BEAMS3D_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_multiion -plasma -depo -suzuki -nobeamdensity
	@cd $(BEAMS3D_TEST_DIR); ./compare.py --file ORBITS_multiion
	@echo ""

test_beams3d_fullorbit:
	@cd $(BEAMS3D_TEST_DIR); rm -f *.h5 *.txt;
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_fullorbit -plasma
	@cd $(BEAMS3D_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_fullorbit -plasma
	@cd $(BEAMS3D_TEST_DIR); ./compare_energy.py --file ORBITS_fullorbit --tol 1.0E-5
	@echo ""

test_beams3d_fullorbit_rkh68:
	@cd $(BEAMS3D_TEST_DIR); rm -f *.h5 *.txt;
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_fullorbit_rkh68 -plasma
	@cd $(BEAMS3D_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xbeams3d -vmec ORBITS_fullorbit_rkh68 -plasma
	@cd $(BEAMS3D_TEST_DIR); ./compare_energy.py --file ORBITS_fullorbit_rkh68 --tol 1.0E-6
	@echo ""

test_fieldlines_full:
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xfieldlines -vmec NCSX_s1 -coil coils.NCSX -vac -full
	@cd $(FIELDLINES_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xfieldlines -vmec NCSX_s1 -coil coils.NCSX -vac -full
	@cd $(FIELDLINES_TEST_DIR); ./compare.py --file NCSX_s1
	@echo ""

test_fieldlines_plasma:
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xfieldlines -vmec NCSX_plasma -plasma -auto
	@cd $(FIELDLINES_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xfieldlines -vmec NCSX_plasma -plasma -auto
	@cd $(FIELDLINES_TEST_DIR); ./compare.py --file NCSX_plasma
	@echo ""

test_fieldlines_mumat:
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xfieldlines -vmec NCSX_s1_mumat -coil coils.NCSX -vac -full -mumat ball_shifted.dat
	@cd $(FIELDLINES_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xfieldlines -vmec NCSX_s1_mumat -coil coils.NCSX -vac -full  -mumat ball_shifted.dat
	@cd $(FIELDLINES_TEST_DIR); ./compare.py --file NCSX_s1_mumat
	@echo ""

test_fieldlines_backflow: FIELDLINES_TEST/fieldlines_NCSX_s1.h5
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xfieldlines -vmec NCSX_s1_coll -coil coils.NCSX -vac -vessel NCSX_wall_trimesh.dat -hitonly -field_start fieldlines_NCSX_s1.h5 114 -backflow
	@cd $(FIELDLINES_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xfieldlines -vmec NCSX_s1_coll -coil coils.NCSX -vac -vessel NCSX_wall_trimesh.dat -hitonly -field_start fieldlines_NCSX_s1.h5 114 -backflow
	@echo ""

test_fieldlines_coll: FIELDLINES_TEST/fieldlines_NCSX_s1.h5
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xfieldlines -vmec NCSX_s1_coll -coil coils.NCSX -vac -vessel NCSX_wall_trimesh_acc0.25v4.dat -hitonly -field_start fieldlines_NCSX_s1.h5 114
	@cd $(FIELDLINES_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xfieldlines -vmec NCSX_s1_coll -coil coils.NCSX -vac -vessel NCSX_wall_trimesh_acc0.25v4.dat -hitonly -field_start fieldlines_NCSX_s1.h5 114
	@cd $(FIELDLINES_TEST_DIR); ./compare.py --file NCSX_s1_coll
	@echo ""

test_fieldlines_coll_ef: FIELDLINES_TEST/fieldlines_NCSX_s1.h5
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xfieldlines -vmec NCSX_s1_coll_ef -coil coils.NCSX_nfp1 -vac -vessel NCSX_wall_trimesh.dat -hitonly -field_start fieldlines_NCSX_s1.h5 114
	@cd $(FIELDLINES_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xfieldlines -vmec NCSX_s1_coll_ef -coil coils.NCSX_nfp1 -vac -vessel NCSX_wall_trimesh.dat -hitonly -field_start fieldlines_NCSX_s1.h5 114
	@echo ""

test_makegrid_coil_opt_free:
	@cd $(STELLOPT_TEST_DIR)/COIL_OPT_FREE;
	@echo $(MYHOME)/xgrid input.COIL_OPT_FREE
	@cd $(STELLOPT_TEST_DIR)/COIL_OPT_FREE; $(MYHOME)/xgrid input.COIL_OPT_FREE
	@echo ""

test_nescoil_tf:
	@cd $(NESCOIL_TEST_DIR); rm -f nescout.*; 
	@echo $(MYHOME)/xnescoil nescin.TF_ONLY
	@cd $(NESCOIL_TEST_DIR); $(MYHOME)/xnescoil nescin.TF_ONLY
	@cd $(NESCOIL_TEST_DIR); ./compare.py --file TF_ONLY
	@echo ""

test_penta_lore:
	@cd $(PENTA_TEST_DIR); rm -f Jprl_vs_roa flows* fluxes* plasma_profiles_check ucontra*; 
	@echo $(MYHOME)/xpenta qhs1T_s20 -100 100 20 0 qhs1T a 0. 2
	@cd $(PENTA_TEST_DIR); $(MYHOME)/xpenta qhs1T_s20 -100 100 20 0 qhs1T a 0. 2
	@echo ""

test_stellopt_lmdif:
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.LMDIF_TEST
	@cd $(STELLOPT_TEST_DIR)/LMDIF_TEST; $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.LMDIF_TEST; rm -f *_opt*
	@cd $(STELLOPT_TEST_DIR)&& ./compare.py --file LMDIF_TEST
	@echo ""

test_stellopt_gade:
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.GADE_TEST
	@cd $(STELLOPT_TEST_DIR)/GADE_TEST; $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.GADE_TEST; rm -f *_opt*
	@cd $(STELLOPT_TEST_DIR) && ./compare.py --file GADE_TEST
	@echo ""

test_stellopt_sa:
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.SA_TEST
	@cd $(STELLOPT_TEST_DIR)/SA_TEST; $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.SA_TEST; rm -f *_opt*
	@cd $(STELLOPT_TEST_DIR) && ./compare.py --file SA_TEST
	@echo ""

test_stellopt_pso:
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.PSO_TEST
	@cd $(STELLOPT_TEST_DIR)/PSO_TEST; $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.PSO_TEST; rm -f *_opt*
	@cd $(STELLOPT_TEST_DIR) && ./compare.py --file PSO_TEST
	@echo ""

test_stellopt_basic:
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.BASIC
	@cd $(STELLOPT_TEST_DIR)/BASIC; $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.BASIC; rm -f *_opt*
	@cd $(STELLOPT_TEST_DIR) && ./compare.py --file BASIC
	@echo ""

test_stellopt_iota_lmdif:
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.IOTA_LMDIF
	@cd $(STELLOPT_TEST_DIR)/IOTA_LMDIF; $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.IOTA_LMDIF; rm -f *_opt*
	@cd $(STELLOPT_TEST_DIR) && ./compare.py --file IOTA_LMDIF
	@echo ""

test_stellopt_recon_tok:
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.RECON_TOK
	@cd $(STELLOPT_TEST_DIR)/RECON_TOK; $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.RECON_TOK; rm -f *_opt*
	@cd $(STELLOPT_TEST_DIR) && ./compare.py --file RECON_TOK
	@echo ""

test_stellopt_tok_r0_delta:
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.TOK_R0_DELTA
	@cd $(STELLOPT_TEST_DIR)/TOK_R0_DELTA; $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.TOK_R0_DELTA; rm -f *_opt*
	@cd $(STELLOPT_TEST_DIR) && ./compare.py --file TOK_R0_DELTA
	@echo ""

test_stellopt_tok_r0_rho:
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.TOK_R0_RHO
	@cd $(STELLOPT_TEST_DIR)/TOK_R0_RHO; $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.TOK_R0_RHO; rm -f *_opt*
	@cd $(STELLOPT_TEST_DIR) && ./compare.py --file TOK_R0_RHO
	@echo ""

test_stellopt_tok_r0_henne:
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.TOK_R0_HENNE
	@cd $(STELLOPT_TEST_DIR)/TOK_R0_HENNE; $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.TOK_R0_HENNE; rm -f *_opt*
	@cd $(STELLOPT_TEST_DIR) && ./compare.py --file TOK_R0_HENNE
	@echo ""

test_stellopt_qhs_lmdif:
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.QHS_LMDIF
	@cd $(STELLOPT_TEST_DIR)/QHS_LMDIF; $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.QHS_LMDIF; rm -f *_opt*
	@cd $(STELLOPT_TEST_DIR) && ./compare.py --file QHS_LMDIF
	@echo ""

test_stellopt_tok_vboot_bootsj:
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.TOK_VBOOT_BOOTSJ
	@cd $(STELLOPT_TEST_DIR)/TOK_VBOOT_BOOTSJ; $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.TOK_VBOOT_BOOTSJ; rm -f *_opt*
	@echo ""

test_stellopt_tok_vboot_sfincs:
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.TOK_VBOOT_SFINCS
	@cd $(STELLOPT_TEST_DIR)/TOK_VBOOT_SFINCS; $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.TOK_VBOOT_SFINCS; rm -f *_opt*
	@echo ""

test_stellopt_coil:
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xstelloptv2 input.COIL_OPT
	@cd $(STELLOPT_TEST_DIR)/COIL_OPT; $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xstelloptv2 input.COIL_OPT; rm -f *_opt*
	@cd $(STELLOPT_TEST_DIR) && ./compare.py --file COIL_OPT
	@echo ""

test_stellopt_coil_free: test_makegrid_coil_opt_free
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xstelloptv2 input.COIL_OPT_FREE
	@cd $(STELLOPT_TEST_DIR)/COIL_OPT_FREE; $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xstelloptv2 input.COIL_OPT_FREE; rm -f *_opt*
	@cd $(STELLOPT_TEST_DIR) && ./compare.py --file COIL_OPT_FREE
	@echo ""

test_stellopt_availenergy:
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xstelloptv2 input.AVAILENERGYOPT;
	@cd $(STELLOPT_TEST_DIR)/AVAILENERGYOPT; $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xstelloptv2 input.AVAILENERGYOPT; rm -f *_opt*
	@cd $(STELLOPT_TEST_DIR) && ./compare.py --file AVAILENERGYOPT
	@echo ""

test_stellopt_terpsichore:
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.TERPSICHORE
	@cd $(STELLOPT_TEST_DIR)/TERPSICHORE; $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.TERPSICHORE; rm -f *_opt*
	@echo ""

test_stellopt_travis:
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xstelloptv2 input.TRAVIS
	@cd $(STELLOPT_TEST_DIR)/TRAVIS; $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xstelloptv2 input.TRAVIS; rm -f *_opt*
	@cd $(STELLOPT_TEST_DIR)/TRAVIS && ./compare.py --file TRAVIS
	@echo ""

#test_stellopt_beams3d:
#	@echo $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xstelloptv2 input.BEAMS3D
#	@cd $(STELLOPT_TEST_DIR)/BEAMS3D; $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xstelloptv2 input.BEAMS3D; rm -f *_opt*
#	@cd $(STELLOPT_TEST_DIR)/BEAMS3D && ./compare_STELLOPT_BEAMS3D.py
#	@echo ""

#test_stellopt_coilopt:
#	@echo $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xstelloptv2 input.COILOPTPP
#	@cd $(STELLOPT_TEST_DIR)/COILOPTPP; $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xstelloptv2 input.COILOPTPP; rm -f *_opt*
#	@echo ""

#test_stellopt_gene:
#	@echo $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xstelloptv2 input.GENE;
#	@cd $(STELLOPT_TEST_DIR)/GENE; $(MPI_RUN) $(MPI_RUN_OPTS_LG) $(MYHOME)/xstelloptv2 input.GENE; rm -f *_opt*
#	@echo ""

#test_stellopt_sfincs:
#	@echo $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.vboot_tokamak_sfincs;
#	@cd $(STELLOPT_TEST_DIR)/vboot_tokamak_sfincs; $(MPI_RUN) $(MPI_RUN_OPTS_MD) $(MYHOME)/xstelloptv2 input.vboot_tokamak_sfincs; rm -f *_opt*
#	@echo ""

test_thrift_analytical:
	@echo $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xthrift -vmec analytical -prof profiles_analytical.h5
	@cd $(THRIFT_TEST_DIR); $(MPI_RUN) $(MPI_RUN_OPTS_SM) $(MYHOME)/xthrift -vmec analytical -prof profiles_analytical.h5
	@cd $(THRIFT_TEST_DIR); ./test_THRIFT.py
	@echo ""

FIELDLINES_TEST/fieldlines_NCSX_s1.h5: 
	@$(MAKE) test_fieldlines_full

clean_test:
	@cd $(VMEC_TEST_DIR); rm -f dcon* jxbout* mercier* threed1* parvmecinfo* wout_ATF.nc \
	wout_DIII-D.nc wout_DIII-D_reset.nc wout_DSHAPE.nc wout_HELIOTRON.nc wout_QAS.nc wout_SOLOVEV.nc
	@cd $(DIAGNO_TEST_DIR); rm -f diagno_bench* diagno_flux* diagno_surf* test_loops_j* test_loops_b*
	@cd $(FIELDLINES_TEST_DIR); rm -f fieldlines_*.h5
	@$(MAKE) SUBDIR=$(STELLOPT_TEST_DIR)/LMDIF_TEST stellopt_cleanup_dir
	@$(MAKE) SUBDIR=$(STELLOPT_TEST_DIR)/GADE_TEST stellopt_cleanup_dir
	@$(MAKE) SUBDIR=$(STELLOPT_TEST_DIR)/BASIC stellopt_cleanup_dir
	@$(MAKE) SUBDIR=$(STELLOPT_TEST_DIR)/BEAMS3D stellopt_cleanup_dir
	@$(MAKE) SUBDIR=$(STELLOPT_TEST_DIR)/COILOPTPP stellopt_cleanup_dir
	@$(MAKE) SUBDIR=$(STELLOPT_TEST_DIR)/COIL_TEST stellopt_cleanup_dir
	@$(MAKE) SUBDIR=$(STELLOPT_TEST_DIR)/GENE stellopt_cleanup_dir
	@$(MAKE) SUBDIR=$(STELLOPT_TEST_DIR)/IOTA_LMDIF stellopt_cleanup_dir
	@$(MAKE) SUBDIR=$(STELLOPT_TEST_DIR)/ONE_ITER stellopt_cleanup_dir
	@$(MAKE) SUBDIR=$(STELLOPT_TEST_DIR)/QHS_LMDIF stellopt_cleanup_dir
	@$(MAKE) SUBDIR=$(STELLOPT_TEST_DIR)/RECON_TOK stellopt_cleanup_dir
	@$(MAKE) SUBDIR=$(STELLOPT_TEST_DIR)/TERPSICHORE stellopt_cleanup_dir
	@$(MAKE) SUBDIR=$(STELLOPT_TEST_DIR)/TOK_R0_DELTA stellopt_cleanup_dir
	@$(MAKE) SUBDIR=$(STELLOPT_TEST_DIR)/TOK_R0_RHO stellopt_cleanup_dir
	@$(MAKE) SUBDIR=$(STELLOPT_TEST_DIR)/TRAVIS stellopt_cleanup_dir
	@$(MAKE) SUBDIR=$(STELLOPT_TEST_DIR)/TOK_VBOOT_SFINCS stellopt_cleanup_dir
	@$(MAKE) SUBDIR=$(STELLOPT_TEST_DIR)/AVAILENERGYOPT stellopt_cleanup_dir

stellopt_cleanup_dir:
	@cd $(SUBDIR); rm -f answers* auto* beams3d* b_norm_eq_* b_norm_init_* b_norm_final_* bnorm.* boot_fit.* boozmn* checkpoint_* \
		coilopt_params.* coils.*.***** coils.*_opt* coil_curvature_* coil_spline*.out curv* dcon* deltamn.* diagno_flux.* diagno_bth.* diagno_seg.* \
		dkes* dprof* fevals* field* fort.* gade* gist* eigenvalues* input.*_min input.*.***** input_dkes.* jacobian.* jprof.* \
		jxb* jBbs* LMsave* log_gene.* map.* map_plane.* mgrid_*_opt*.nc mgrid_*.*****.nc mercier* mom* neo* nrg* opt* parameters_* \
		parvmecinfo* results* rhomn* RZ* stellopt.* stellopt_mpi tprof* wout* temp_input.* terpsichore_eq.* terpsichore_16.* \
		terpsichore_17.* terpsichore_19.* terpsichore_22.* terpsichore_23.* threed1.* tv_out_* txport* xvec.* uv_* \
		var_* vsp*
	

help:
	@echo "TESTING OF STELLOPT BUILDS"
	@echo "   ENVIRONMENT VARIABLES (make.inc)"
	@echo "      MPI_RUN:         " $(MPI_RUN)
	@echo "      MPI_RUN_OPTS:    " $(MPI_RUN_OPTS)
	@echo "      MPI_RUN_OPTS_SM: " $(MPI_RUN_OPTS_SM)
	@echo "      MPI_RUN_OPTS_MD: " $(MPI_RUN_OPTS_MD)
	@echo "      MPI_RUN_OPTS_LG: " $(MPI_RUN_OPTS_LG)
	@echo ""
	@echo "      LAEOPT:          " $(LAEOPT)
	@echo "      LCOILOPT:        " $(LCOILOPT)
	@echo "      LGENE:           " $(LGENE)
	@echo "      LREGCOIL:        " $(LREGCOIL)
	@echo "      LSINFCS:         " $(LSFINCS)
	@echo "      LTERPSICHORE:    " $(LTERPSICHORE)
	@echo "      LTRAVIS:         " $(LTRAVIS)
	@echo ""
	@echo "   COMMANDS"
	@echo "      test_indexing   Testing of linear to 3D indexing"
	@echo "      test_beams3d    Tesing of BEAMS3D"
	@echo "      test_diagno     Tesing of DIAGNO"
	@echo "      test_fieldlines Tesing of FIELDLINES"
	@echo "      test_PENTA      Tesing of PENTA"
	@echo "      test_stellopt   Tesing of STELLOPT"
	@echo "      test_thrift_atf Tesing of THRIFT (ATF Case)"
	@echo "      test_vmec       Tesing of VMEC"
	@echo "      clean_test      Remove files generated by tests"
