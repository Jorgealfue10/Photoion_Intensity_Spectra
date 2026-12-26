FC = gfortran
FFLAGS = -O3 -Wall -Wextra

EXE = main_ints
LIB_DIR = lib
BUILD_DIR = build

LIB_OBJ = $(addprefix $(BUILD_DIR)/,logging.o spline_cubic.o read_DUO_data.o \
          dyson_comp.o read_inp.o rovib_comps.o transitions_calcs.o)
OBJ = $(LIB_OBJ) $(BUILD_DIR)/main.o
MOD = $(addprefix $(BUILD_DIR)/,mod_log.mod mod_spline.mod read_data.mod dyson_calc.mod \
      readinps.mod rovib_calcs.mod ints_trans.mod)

$(EXE): $(OBJ)
	$(FC) $(LDFLAGS) -o $@ $^ $(LDLIBS)

# Dependencies on modules imported with USE.
$(BUILD_DIR)/spline_cubic.o: $(BUILD_DIR)/logging.o  
$(BUILD_DIR)/read_DUO_data.o: $(BUILD_DIR)/logging.o  
$(BUILD_DIR)/dyson_comp.o: $(BUILD_DIR)/logging.o $(BUILD_DIR)/logging.o  $(BUILD_DIR)/spline_cubic.o
$(BUILD_DIR)/read_inp.o: $(BUILD_DIR)/logging.o $(BUILD_DIR)/read_DUO_data.o $(BUILD_DIR)/dyson_comp.o
$(BUILD_DIR)/rovib_comps.o: $(BUILD_DIR)/logging.o $(BUILD_DIR)/spline_cubic.o $(BUILD_DIR)/read_DUO_data.o
$(BUILD_DIR)/transitions_calcs.o: $(BUILD_DIR)/logging.o $(BUILD_DIR)/spline_cubic.o \
    $(BUILD_DIR)/read_DUO_data.o $(BUILD_DIR)/dyson_comp.o $(BUILD_DIR)/rovib_comps.o

$(BUILD_DIR)/main.o: main.F08 $(LIB_OBJ) | $(BUILD_DIR)
	$(FC) $(FFLAGS) -J$(BUILD_DIR) -I$(BUILD_DIR) -c $< -o $@

$(BUILD_DIR)/%.o: $(LIB_DIR)/%.F08 | $(BUILD_DIR)
	$(FC) $(FFLAGS) -J$(BUILD_DIR) -I$(BUILD_DIR) -c $< -o $@

$(BUILD_DIR):
	mkdir -p $@

.PHONY: clean
clean:
	$(RM) $(EXE) $(OBJ) $(MOD)
