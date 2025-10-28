

# EvtGen und ROOT (ohne Pythia/CLHEP)
EVTGEN_INCLUDE = /home/hvdsmagt/EvtGen/R02-02-03/include
EVTGEN_LIB = /home/hvdsmagt/EvtGen/R02-02-03/lib
#EVTGEN_INCLUDE = /home/hvdsmagt/EvtGen/evtgen/include
#EVTGEN_LIB = /home/hvdsmagt/EvtGen/evtgen/lib

ROOT_INCLUDE = /snap/root-framework/954/usr/local/include
ROOT_LIB = /snap/root-framework/954/usr/local/lib

# EvtGen und ROOT (ohne Pythia/CLHEP) for mac
#EVTGEN_INCLUDE = /Users/henryvandersmagt/Master/EvtGen/realrepo/evtgen/include
#EVTGEN_LIB = /Users/henryvandersmagt/Master/EvtGen/realrepo/evtgen/build/lib
#ROOT_INCLUDE = /usr/local/Cellar/root/6.34.08/include/root
#ROOT_LIB = /usr/local/Cellar/root/6.34.08/lib/root

THREEBODYDECAYS_INCLUDE = /home/hvdsmagt/EvtGen/R02-02-03/src/EvtGenModels/ThreeBodyDecays/include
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

xic_pol: xic_pol.cpp
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

xic_pol_old: xic_pol_old.cpp
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

xic_pol_single_model: xic_pol_single_model.cpp
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

xic_pol_models: xic_pol_models.cpp
	$(CXX) $(CXXFLAGS) $^ -o $@ $(LDFLAGS)

.PHONY: clean
clean:
	rm -f xic_pol mainXic2pKpi
	rm -f xic_pol_old
	rm -f xic_pol_single_model
