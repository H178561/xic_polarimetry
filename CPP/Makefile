

# EvtGen und ROOT (ohne Pythia/CLHEP)
EVTGEN_INCLUDE = /home/hvdsmagt/EvtGen/R02-02-03/include
EVTGEN_LIB = /home/hvdsmagt/EvtGen/R02-02-03/build/lib
#EVTGEN_INCLUDE = /home/hvdsmagt/EvtGen/evtgen/include
#EVTGEN_LIB = /home/hvdsmagt/EvtGen/evtgen/build/lib

ROOT_INCLUDE = /snap/root-framework/954/usr/local/include
ROOT_LIB = /snap/root-framework/954/usr/local/lib

# EvtGen und ROOT (ohne Pythia/CLHEP) for mac
#EVTGEN_INCLUDE = /Users/henryvandersmagt/Master/EvtGen/realrepo/evtgen/include
#EVTGEN_LIB = /Users/henryvandersmagt/Master/EvtGen/realrepo/evtgen/build/lib
#ROOT_INCLUDE = /usr/local/Cellar/root/6.34.08/include/root
#ROOT_LIB = /usr/local/Cellar/root/6.34.08/lib/root

THREEBODYDECAYS_INCLUDE = /home/hvdsmagt/EvtGen/R02-02-03/src/EvtGenModels/ThreeBodyDecays/include
#THREEBODYDECAYS_INCLUDE = /home/hvdsmagt/EvtGen/evtgen/EvtGenBase/ThreeBodyDecays/include

#THREEBODYDECAYS_INCLUDE = /Users/henryvandersmagt/Master/ThreeBodyDecays/include

CXX = g++
CXXFLAGS = -std=c++17 -O2 -I$(EVTGEN_INCLUDE) -I$(ROOT_INCLUDE) -I$(THREEBODYDECAYS_INCLUDE)
#LDFLAGS = -L$(EVTGEN_LIB) -lEvtGen -lEvtGenExternal -lHepMC3 -Wl,-rpath,$(EVTGEN_LIB)
LDFLAGS = -L$(EVTGEN_LIB) -lEvtGen -Wl,-rpath,$(EVTGEN_LIB) \
			-L$(ROOT_LIB) -Wl,-rpath,$(ROOT_LIB) \
          	-lCore -lImt -lRIO -lNet -lHist -lGraf -lGraf3d -lGpad -lROOTVecOps -lTree -lTreePlayer -lRint -lPostscript -lMatrix -lPhysics -lMathCore -lThread -lROOTNTuple -lMultiProc -lROOTDataFrame -lROOTNTupleUtil \
          	-pthread -lm -ldl -rdynamic

lc_pol: lc_pol.cpp
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

lc_pol_newgrid: lc_pol_newgrid.cpp
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

xic_pol: xic_pol.cpp
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

xic_pol_old: xic_pol_old.cpp
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

xic_pol_single_model: xic_pol_single_model.cpp
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

xic_pol_models: xic_pol_models.cpp
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

xic_pol_models_oldgrid: xic_pol_models_oldgrid.cpp
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

xic_component_intensities: xic_component_intensities.cpp
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

xic_component_intensitie_test: xic_component_intensitie_test.cpp
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

xic_component_intensities_stat: stat_uncertainty/xic_component_intensities_stat.cpp
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

xic_model_uncertainties: xic_model_uncertainties.cpp
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

xic_model_uncertainties_stat: stat_uncertainty/xic_model_uncertainties_stat.cpp
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

xic_pol_intensities: xic_pol_intensities.cpp
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

lc_alpha_sum: lc_alpha_sum.cpp
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

xic_pol_stat: xic_pol_stat.cpp
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

K_star_study: K_star_study.cpp
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

resonancestudy: resonancestudy.cpp
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

read_polarimetry_uncertainties: read_polarimetry_uncertainties.cpp
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

.PHONY: clean
clean:
	rm -f xic_pol mainXic2pKpi
	rm -f xic_pol_old
	rm -f xic_pol_single_model
	rm -f xic_component_intensities
	rm -f xic_component_intensitie_test
	rm -f xic_model_uncertainties
	rm -f xic_pol_intensities
	rm -f $(EVTGEN_THREEBODY_OBJ)
