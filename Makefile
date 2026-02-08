NAME := simio_analyze
CXX := g++
CC := gcc
AR := ar
RM := rm -f
MKDIR_P := mkdir -p

INCS := -Iinclude -Ireader/include
CXXFLAGS := -std=c++17 -O2 -Wall -Wextra -Wpedantic $(INCS) -pthread
CFLAGS := -O2 -Wall -Wextra -Wpedantic $(INCS)

# ---------- Colors ----------
GREEN  := \033[1;32m
YELLOW := \033[1;33m
RED    := \033[1;31m
RESET  := \033[0m

READER_DIR := reader
READER_LIB := build/reader/libreader.a

CPPFILES := \
	src/gro_reader.cpp \
	src/gro_analysis.cpp \
	src/thread_work.cpp \
	src/traj_window.cpp \
	src/analysis_runner.cpp \
	src/modules/density_z.cpp \
	src/modules/density_x_in_z_gate.cpp \
	src/modules/gate_lr.cpp \
	src/property_pipeline.cpp \
	src/runner.cpp \
	apps/simio_analyze.cpp

OBJDIR := build/obj
OBJS := $(CPPFILES:%.cpp=$(OBJDIR)/%.o)
DEPS := $(OBJS:.o=.d)

.PHONY: all clean fclean re reader

all: $(READER_LIB) $(NAME)
	@printf "%bMake success: %s%b\n" "$(GREEN)" "$(NAME)" "$(RESET)"

$(NAME): $(OBJS) $(READER_LIB)
	@printf "%b[LINK]%b %s\n" "$(YELLOW)" "$(RESET)" "$@"
	$(CXX) $(CXXFLAGS) $(OBJS) $(READER_LIB) -o $@
	@printf "%bMake success: %s%b\n" "$(GREEN)" "$@" "$(RESET)"

reader: $(READER_LIB)

$(READER_LIB):
	@printf "%b[MAKE]%b reader\n" "$(YELLOW)" "$(RESET)"
	$(MAKE) -C $(READER_DIR)

$(OBJDIR)/%.o: %.cpp
	@$(MKDIR_P) $(dir $@)
	@printf "%b[CC]%b %s\n" "$(YELLOW)" "$(RESET)" "$<"
	$(CXX) $(CXXFLAGS) -MMD -MP -c $< -o $@

clean:
	@printf "%b[CLEAN]%b objects & deps\n" "$(YELLOW)" "$(RESET)"
	$(RM) $(OBJS) $(DEPS)
	@$(MAKE) -C $(READER_DIR) clean || true

fclean: clean
	@printf "%b[FCLEAN]%b %s\n" "$(YELLOW)" "$(RESET)" "$(NAME)"
	$(RM) $(NAME)
	@$(MAKE) -C $(READER_DIR) fclean || true

re: fclean all

-include $(DEPS)
