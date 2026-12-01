CC        = gcc
CPPFLAGS  = -Isrc -MMD -MP
CFLAGS    = -O3 -Wall -Wextra
DBGFLAGS  = -O1 -g -Wall -Wextra -fsanitize=address,undefined
LDLIBS    = -lm -lz

TARGET    = repeatnet
SRCDIR    = src
SRCS      = $(SRCDIR)/repeatnet.c \
            $(SRCDIR)/common.c \
            $(SRCDIR)/config.c \
            $(SRCDIR)/hash.c \
            $(SRCDIR)/kmer.c \
            $(SRCDIR)/readseq.c \
            $(SRCDIR)/graph.c \
            $(SRCDIR)/assemble.c

BUILD_DIR = build
REL_DIR   = $(BUILD_DIR)/release
DBG_DIR   = $(BUILD_DIR)/debug

REL_OBJS  = $(patsubst $(SRCDIR)/%.c,$(REL_DIR)/%.o,$(SRCS))
DBG_OBJS  = $(patsubst $(SRCDIR)/%.c,$(DBG_DIR)/%.o,$(SRCS))
DEPS      = $(REL_OBJS:.o=.d) $(DBG_OBJS:.o=.d)

.PHONY: all debug clean

all: $(TARGET)

$(TARGET): $(REL_OBJS) $(REL_DIR)/.mode
	$(CC) $(CFLAGS) $(REL_OBJS) -o $(TARGET) $(LDLIBS)

$(REL_DIR)/%.o: $(SRCDIR)/%.c | $(REL_DIR)
	$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@

$(REL_DIR)/.mode: | $(REL_DIR)
	@rm -f $(DBG_DIR)/.mode $(DBG_DIR)/.built
	@touch $@

# Sanitizer build for debugging memory/UB issues
debug: $(DBG_DIR)/.built

$(DBG_DIR)/.built: $(DBG_OBJS) $(DBG_DIR)/.mode
	$(CC) $(DBGFLAGS) $(DBG_OBJS) -o $(TARGET) $(LDLIBS)
	@touch $@

$(DBG_DIR)/%.o: $(SRCDIR)/%.c | $(DBG_DIR)
	$(CC) $(CPPFLAGS) $(DBGFLAGS) -c $< -o $@

$(DBG_DIR)/.mode: | $(DBG_DIR)
	@rm -f $(REL_DIR)/.mode $(DBG_DIR)/.built
	@touch $@

$(REL_DIR) $(DBG_DIR):
	@mkdir -p $@

clean:
	rm -rf $(TARGET) $(BUILD_DIR)

-include $(DEPS)
