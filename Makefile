.SECONDARY:

# the directories of the program
TOP := $(shell pwd)/
BUILD := $(TOP)build/
INCLUDE := $(TOP)include/
SRC := $(TOP)src/
BIN := $(TOP)bin/
OBJ := $(BUILD)obj/
TAR_OBJ := $(BUILD)tar_obj/

# add the includes
add_includes = -I$(INCLUDE)

# find the CXX libraries
CXXLIBS =
CXXLIBS += $(shell root-config --libs)

# decide the compile
CXX = g++

# add the cflags
# CXXFLAGS = -O2 -w -fPIC $(add_includes)
CXXFLAGS = -O2 -Wall -fPIC $(add_includes)
CXXFLAGS += $(shell root-config --cflags)

# the files of the program
headers = $(wildcard $(INCLUDE)*.hh)
sources = $(wildcard $(SRC)*.cc)
objects = $(patsubst $(SRC)%.cc, $(OBJ)%.o, $(sources))
tar_src = $(wildcard $(TOP)*.cc)
targets = $(patsubst $(TOP)%.cc, $(BIN)%, $(tar_src))

# com_hed = $(wildcard $(COM_INCLUDE)*.hh)
# com_src = $(wildcard $(COM_SRC)*.cc)
# com_obj = $(patsubst $(COM_SRC)%.cc, $(COM_OBJ)%.o, $(com_src))


######################## Make Projects ###########################

all: $(targets)
$(BIN)%: $(TAR_OBJ)%.o $(objects) # $(com_obj)
	$(CXX) $(CXXFLAGS) $^ $(CXXLIBS) -o $(BIN)$(notdir $@)
-include $(TAR_OBJ)*.d
$(TAR_OBJ)%.o: $(TOP)%.cc
	$(CXX) $(CXXFLAGS) -c -MMD $(TOP)$(notdir $<) -o $(TAR_OBJ)$(notdir $@)
-include $(OBJ)*.d
$(OBJ)%.o: $(SRC)%.cc
	$(CXX) $(CXXFLAGS) -c -MMD $(SRC)$(notdir $<) -o $(OBJ)$(notdir $@)

######################### Make Clean #############################

clean:
	rm -rf $(OBJ)*.o
	rm -rf $(OBJ)*.d
	rm -rf $(TAR_OBJ)*.o
	rm -rf $(TAR_OBJ)*.d
	rm -rf $(BIN)*

######################### Make Gen_json #############################

gen_json:
	@rm -rf $(BUILD)compile_commands.json
	@echo "[" >> $(BUILD)compile_commands.json
	@echo "  {" >> $(BUILD)compile_commands.json
	@echo "    \"directory\": \"$(BUILD)\"," >> $(BUILD)compile_commands.json
	@echo "    \"command\": \"$(CXX) $(CXXFLAGS)\"," >> $(BUILD)compile_commands.json
	@echo "    \"file\": \"\"" >> $(BUILD)compile_commands.json
	@echo "  }" >> $(BUILD)compile_commands.json
	@echo "]" >> $(BUILD)compile_commands.json


.PHONY: all clean gen_json
