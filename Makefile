# Nome do compilador
CXX = g++

# Opções de compilação
CXXFLAGS = -std=c++17 -fopenmp -Wall -Wextra -lboost_program_options -g


#Diretórios
SRC_DIR = src
OBJ_DIR = obj
BIN_DIR = .

# Nome do executável
TARGET = PRAIA

# Lista de arquivos fonte
SOURCES = $(wildcard $(SRC_DIR)/*.cpp)

# Lista de arquivos objeto
OBJECTS = $(SOURCES:$(SRC_DIR)/%.cpp=$(OBJ_DIR)/%.o)

# Regra padrão para compilar tudo
all: $(BIN_DIR)/$(TARGET)

# Regra para compilar o executável
$(BIN_DIR)/$(TARGET): $(OBJECTS) | $(BIN_DIR)
	$(CXX) $(OBJECTS) -o $@ $(CXXFLAGS)

# Regra para compilar os arquivos objeto
$(OBJ_DIR)/%.o: $(SRC_DIR)/%.cpp | $(OBJ_DIR)
	$(CXX) $(CXXFLAGS) -c $< -o $@

# Diretório de objetos
$(OBJ_DIR):
	mkdir -p $(OBJ_DIR)

# Diretório binário
$(BIN_DIR):
	mkdir -p $(BIN_DIR)

# Limpeza dos arquivos objeto
clean:
	rm -rf $(OBJ_DIR)/*.o $(BIN_DIR)/$(TARGET)

# Phony targets
.PHONY: all clean
