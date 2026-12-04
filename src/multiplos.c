    #include <stdio.h>
    #include <stdlib.h>
    #include <string.h>

    #define QUANTIDADE_AMINOACIDOS 20

    const char ORDEM_BLOSUM62[] = "ARNDCQEGHILKMFPSTWYV";

    const int BLOSUM62[QUANTIDADE_AMINOACIDOS][QUANTIDADE_AMINOACIDOS] = {
        { 4, -1, -2, -2,  0, -1, -1,  0, -2, -1, -1, -1, -1, -2, -1,  1,  0, -3, -2,  0},
        {-1,  5,  0, -2, -3,  1,  0, -2,  0, -3, -2,  2, -1, -3, -2, -1, -1, -3, -2, -3},
        {-2,  0,  6,  1, -3,  0,  0,  0,  1, -3, -3,  0, -2, -3, -2,  1,  0, -4, -2, -3},
        {-2, -2,  1,  6, -3,  0,  2, -1, -1, -3, -4, -1, -3, -3, -1,  0, -1, -4, -3, -3},
        { 0, -3, -3, -3,  9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1},
        {-1,  1,  0,  0, -3,  5,  2, -2,  0, -3, -2,  1,  0, -3, -1,  0, -1, -2, -1, -2},
        {-1,  0,  0,  2, -4,  2,  5, -2,  0, -3, -3,  1, -2, -3, -1,  0, -1, -3, -2, -2},
        { 0, -2,  0, -1, -3, -2, -2,  6, -2, -4, -4, -2, -3, -3, -2,  0, -2, -2, -3, -3},
        {-2,  0,  1, -1, -3,  0,  0, -2,  8, -3, -3, -1, -2, -1, -2, -1, -2, -2,  2, -3},
        {-1, -3, -3, -3, -1, -3, -3, -4, -3,  4,  2, -3,  1,  0, -3, -2, -1, -3, -1,  3},
        {-1, -2, -3, -4, -1, -2, -3, -4, -3,  2,  4, -2,  2,  0, -3, -2, -1, -2, -1,  1},
        {-1,  2,  0, -1, -3,  1,  1, -2, -1, -3, -2,  5, -1, -3, -1,  0, -1, -3, -2, -2},
        {-1, -1, -2, -3, -1,  0, -2, -3, -2,  1,  2, -1,  5,  0, -2, -1, -1, -1, -1,  1},
        {-2, -3, -3, -3, -2, -3, -3, -3, -1,  0,  0, -3,  0,  6, -4, -2, -2,  1,  3, -1},
        {-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4,  7, -1, -1, -4, -3, -2},
        { 1, -1,  1,  0, -1,  0,  0,  0, -1, -2, -2,  0, -1, -2, -1,  4,  1, -3, -2, -2},
        { 0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1,  1,  5, -2, -2,  0},
        {-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1,  1, -4, -3, -2, 11,  2, -3},
        {-2, -2, -2, -3, -2, -1, -2, -3,  2, -1, -1, -2, -1,  3, -3, -2, -2,  2,  7, -1},
        { 0, -3, -3, -3, -1, -2, -2, -3, -3,  3,  1, -2,  1, -1, -2, -2,  0, -3, -1,  4}
    };

    typedef struct {
        char *sequencia_1;
        char *sequencia_2;
        int pontuacao;
    } Resultado;

    typedef struct{
        char *id;
        char *sequencia;
        size_t qtdAmin;
        size_t qtdMemoria;
    } Fasta;

    int converteCharBLOSUM62(char x){
        int charConvertido = -1;

        for(size_t i = 0; ORDEM_BLOSUM62[i] != '\0'; i++){
            if(ORDEM_BLOSUM62[i] == x){
                charConvertido = i;
        }
    }
    return charConvertido;
    }

    int alinhar(const char *entrada_1, const char *entrada_2,
                int penalidade_gap, Resultado *resultado) {

                    if(penalidade_gap > 0){
                        return 0;
                    }

                    size_t entrada_1Tamanho = strlen(entrada_1), entrada_2Tamanho = strlen(entrada_2);

                    for(size_t i = 0; i < entrada_1Tamanho; i++){
                        if(converteCharBLOSUM62(entrada_1[i]) == -1){
                            return 0;
                        }
                    }
                    for(size_t i = 0; i < entrada_2Tamanho; i++){
                        if(converteCharBLOSUM62(entrada_2[i]) == -1){
                            return 0;
                        }
                    }

                    int *m = malloc((entrada_1Tamanho + 1) * (entrada_2Tamanho + 1) * sizeof(int));
                    if(m == NULL){
                        return 0;
                    }

                    char *dir = malloc((entrada_1Tamanho + 1) * (entrada_2Tamanho + 1) * sizeof(char));
                    if(dir == NULL){
                        free(m);
                        return 0;
                    }

                    m[0] = 0;
                    for(size_t i = 1; i <= entrada_1Tamanho; i++){
                        m[i * (entrada_2Tamanho + 1)] = m[(i - 1) * (entrada_2Tamanho + 1)] + penalidade_gap;
                        dir[i * (entrada_2Tamanho + 1)] = 'A';
                    }
                    for(size_t j = 1; j <= entrada_2Tamanho; j++){
                        m[j] = m[j - 1] + penalidade_gap;
                        dir[j] = 'E';
                    }
                    for(size_t i = 1; i <= entrada_1Tamanho; i++){
                        for(size_t j = 1; j <= entrada_2Tamanho; j++){
                            int indice1 = converteCharBLOSUM62(entrada_1[i -1]);
                            int indice2 = converteCharBLOSUM62(entrada_2[j - 1]);
                            if(indice1 == -1 || indice2 == -1){
                                free(m);
                                free(dir);
                                return 0;
                            }
                                int diagonal = m[(i - 1) * (entrada_2Tamanho + 1) + (j - 1)] + BLOSUM62[indice1][indice2];
                                int acima = m[(i - 1) * (entrada_2Tamanho + 1) + (j)] + penalidade_gap;
                                int esquerda = m[(i) * (entrada_2Tamanho + 1) + (j - 1)] + penalidade_gap;

                                int maior = diagonal;
                                char chardir = 'D';
                                if(acima > maior){
                                    maior = acima;
                                    chardir = 'A';
                                }
                                if(esquerda > maior){
                                    maior = esquerda;
                                    chardir = 'E';
                                }
                            
                                m[(i) * (entrada_2Tamanho + 1) + (j)] = maior;
                                dir[(i) * (entrada_2Tamanho + 1) + (j)] = chardir;
        
                        }
                    }
                    resultado->pontuacao = m[entrada_1Tamanho * (entrada_2Tamanho + 1) + entrada_2Tamanho];
                    resultado->sequencia_1 = malloc((entrada_1Tamanho + entrada_2Tamanho + 1) * sizeof(char));
                    resultado->sequencia_2 = malloc((entrada_1Tamanho + entrada_2Tamanho + 1) * sizeof(char));

                    if (resultado->sequencia_1 == NULL) {
                        free(resultado->sequencia_2);
                        resultado->sequencia_2 = NULL;
                        free(m);
                        free(dir);
                        return 0;
                    }
                    if (resultado->sequencia_2 == NULL) {
                        free(resultado->sequencia_1);
                        resultado->sequencia_1 = NULL;
                        free(m);
                        free(dir);
                        return 0;
                    }
                    size_t i = entrada_1Tamanho;
                    size_t j = entrada_2Tamanho;
                    size_t posAlin = 0;

                    while(i != 0 || j != 0){
                        char tracedir = dir[(i) * (entrada_2Tamanho + 1) + (j)];

                        if(tracedir == 'D'){
                            resultado->sequencia_1[posAlin] = entrada_1[i - 1];
                            resultado->sequencia_2[posAlin] = entrada_2[j - 1];
                            i--;
                            j--;
                            posAlin++;
                        }else if(tracedir == 'A'){
                            resultado->sequencia_1[posAlin] = entrada_1[i - 1];
                            resultado->sequencia_2[posAlin] = '-';
                            i--;
                            posAlin++;
                        }else if(tracedir == 'E'){
                            resultado->sequencia_1[posAlin] = '-';
                            resultado->sequencia_2[posAlin] = entrada_2[j - 1];
                            j--;
                            posAlin++;
                    }
                }

                resultado->sequencia_1[posAlin] = '\0';
                resultado->sequencia_2[posAlin] = '\0';

                for(size_t i = 0; i < posAlin / 2; i++){
                    char trocaChar = resultado->sequencia_1[i]; 
                    resultado->sequencia_1[i] = resultado->sequencia_1[posAlin - i - 1];
                    resultado->sequencia_1[posAlin - i - 1] = trocaChar;

                    trocaChar = resultado->sequencia_2[i]; 
                    resultado->sequencia_2[i] = resultado->sequencia_2[posAlin - i - 1];
                    resultado->sequencia_2[posAlin - i - 1] = trocaChar;
                }

                free(m);
                free(dir);

        (void)entrada_1;
        (void)entrada_2;
        (void)penalidade_gap;
        (void)resultado;

        return 1;
    }

    int multiAlinha(int argc, char **argv, int penalidade_gap){

        if(argc < 4 || argc % 2 != 0){
            return 0;
        }

        for(int i = 1; i + 1 < argc - 1; i+= 2){
            Resultado resultado = {NULL, NULL, 0};
            if(alinhar(argv[i], argv[i + 1], penalidade_gap, &resultado) == 0){
                fprintf(stderr, "Erro no alinhamento\n");
                return 0;
            }
            printf("Pontuacao: %d\n", resultado.pontuacao);
            printf("%s\n", resultado.sequencia_1);
            printf("%s\n", resultado.sequencia_2);

            free(resultado.sequencia_1);
            free(resultado.sequencia_2); 
        }
        return 1;
    }

    void eventosAlin(const Resultado *resultado){
        size_t correspondencia = 0, substituicoes = 0, insercoes = 0, delecoes = 0;
        size_t qtdAmino1 = 0, qtdAmino2 = 0;
        for(size_t i = 0; resultado->sequencia_1[i] != '\0'; i++){
            
            if(resultado->sequencia_1[i] != '-'){
                qtdAmino1++;
            }
            if(resultado->sequencia_2[i] != '-'){
                qtdAmino2++;
            }

            if(resultado->sequencia_1[i] == resultado->sequencia_2[i]){
                correspondencia++;
            }else if(resultado->sequencia_1[i] == '-'){
                insercoes++;
                printf("Coluna do alinhamento: %zu, Aminoacido inserido: %c, Posicao na segunda sequencia original %zu\n", i + 1, resultado->sequencia_2[i],
                    qtdAmino2);
            }else if(resultado->sequencia_2[i] == '-'){
                delecoes++;
                printf("Coluna do alinhamento: %zu, Aminoacido removido: %c, Posicao na primeira sequencia original %zu\n", i + 1, resultado->sequencia_1[i],
                    qtdAmino1);
            }else{
                substituicoes++;
                int indiceBLOSUMSeq1 = converteCharBLOSUM62(resultado->sequencia_1[i]);
                int indiceBLOSUMSeq2 = converteCharBLOSUM62(resultado->sequencia_2[i]);

                int pontuacaoSubs = BLOSUM62[indiceBLOSUMSeq1][indiceBLOSUMSeq2];

                printf("Substituicao em %zu, %c por %c, Pontuacao da substituicao: %d, Posicao original na sequencia 1: %zu, Posicao original na sequencia 2: %zu\n", i + 1, 
                    resultado->sequencia_1[i], resultado->sequencia_2[i], pontuacaoSubs, qtdAmino1, qtdAmino2);
            }
        }

        printf("Correspondencias: %zu\n", correspondencia);
        printf("Substituicoes: %zu\n", substituicoes);
        printf("Insercoes: %zu\n", insercoes);
        printf("Delecoes: %zu\n", delecoes);
    }

    int validadorFB(const char *entrada_1, const char *entrada_2, int penalidade_gap, size_t i, size_t j){
        if(i == strlen(entrada_1) && j == strlen(entrada_2)){
            return 0;
        }
        if(i == strlen(entrada_1)){
            int cont = ((int)strlen(entrada_2) - (int)j) * penalidade_gap;
            return cont;
        }
        if(j == strlen(entrada_2)){
            int cont = ((int)strlen(entrada_1) - (int)i) * penalidade_gap;
            return cont;
        }

        int indice1 = converteCharBLOSUM62(entrada_1[i]), indice2 = converteCharBLOSUM62(entrada_2[j]);

        int diagonal = BLOSUM62[indice1][indice2] + validadorFB(entrada_1, entrada_2, penalidade_gap, i + 1, j + 1);
        int acima  = penalidade_gap + validadorFB(entrada_1, entrada_2, penalidade_gap, i + 1, j);
        int esquerda = penalidade_gap + validadorFB(entrada_1, entrada_2, penalidade_gap, i, j + 1);

        int maior = diagonal;

        if(acima > maior){
            maior = acima;
        }
        if(esquerda > maior){
            maior = esquerda;
        }
        
        return maior;
    }

    int main(int argc, char **argv) {
        int penalidade_gap;

        if (argc != 3) {
            fprintf(stderr, "Uso: %s ARQUIVO_FASTA PENALIDADE_GAP\n", argv[0]);
            return EXIT_FAILURE;
        }

        penalidade_gap = atoi(argv[2]);

        FILE *arquivo = fopen(argv[1], "r");
        if(arquivo == NULL){
            fprintf(stderr, "Erro ao abrir arquivo\n");
            return EXIT_FAILURE;
        }

        Fasta *sequencias = NULL;
        size_t qtdSequencias = 0;

        char linha[256];
        while(fgets(linha, sizeof(linha), arquivo) != NULL){
            if(linha[0] == '>'){
                if(strlen(linha) == sizeof(linha) - 1 && linha[sizeof(linha) - 2] != '\n'){
                    fprintf(stderr, "Cabecalho FASTA grande demais\n");
                    fclose(arquivo);
                    return EXIT_FAILURE;
                }

            if(linha[1] == '\0' || linha[1] == '\n' || linha[1] == '\r'){
                fprintf(stderr, "Cabeçalho FASTA vazio\n");
                fclose(arquivo);

                return EXIT_FAILURE;
            }

                qtdSequencias++;
            }else{

            }
        }

        if(qtdSequencias < 2){
            fprintf(stderr, "O arquivo deve conter pelo menos 2 sequencias\n");
            fclose(arquivo);
            return EXIT_FAILURE;
        }

        sequencias = malloc(qtdSequencias * sizeof(Fasta));

        if(sequencias == NULL){
            fprintf(stderr, "Erro ao alocar memoria\n");
            fclose(arquivo);
            return EXIT_FAILURE;
        }
        
        rewind(arquivo);

        size_t indiceSequencia = 0;

        while(fgets(linha, sizeof(linha), arquivo) != NULL){
            if(linha[0] == '>'){
                sequencias[indiceSequencia].id = NULL;
                sequencias[indiceSequencia].sequencia = NULL;
                sequencias[indiceSequencia].qtdAmin = 0;
                sequencias[indiceSequencia].qtdMemoria = 0;
                indiceSequencia++;
            }else{
                if(indiceSequencia == 0){
                fprintf(stderr, "Arquivo FASTA invalido\n");
                free(sequencias);
                fclose(arquivo);

                return EXIT_FAILURE;
                }
                for(size_t i = 0; linha[i] != '\0' && linha[i] != '\n' && linha[i] != '\r'; i++){
                    sequencias[indiceSequencia - 1].qtdAmin++;
                }
            }
        }

        for(size_t i = 0; i < qtdSequencias; i++){
            if(sequencias[i].qtdAmin == 0){
                fprintf(stderr, "Sequencia FASTA vazia\n");
                free(sequencias);
                fclose(arquivo);

                return EXIT_FAILURE;
            }
        }

        for(size_t i = 0; i < qtdSequencias; i++){
            sequencias[i].qtdMemoria = sequencias[i].qtdAmin + 1;
            sequencias[i].sequencia = malloc(sequencias[i].qtdMemoria);
            if(sequencias[i].sequencia == NULL){
                fprintf(stderr, "Erro ao alocar memoria\n");
                
                for(size_t j = 0; j < i; j++){
                    free(sequencias[j].sequencia);
                }
                    free(sequencias);
                fclose(arquivo);
            return EXIT_FAILURE;
        }
        }

        rewind(arquivo);
        indiceSequencia = 0;
        size_t posicao = 0;

        while(fgets(linha, sizeof(linha), arquivo) != NULL){
            if(linha[0] == '>'){
            size_t tamanhoId = 0;

            for(size_t i = 1; linha[i] != '\0' && linha[i] != '\n' && linha[i] != '\r'; i++){
                tamanhoId++;
            }

            sequencias[indiceSequencia].id = malloc(tamanhoId + 1);

            if(sequencias[indiceSequencia].id == NULL){
                fprintf(stderr, "Erro ao alocar memoria\n");

                for(size_t i = 0; i < qtdSequencias; i++){
                    free(sequencias[i].id);
                    free(sequencias[i].sequencia);
                }

                free(sequencias);
                fclose(arquivo);
                return EXIT_FAILURE;
            }

            for(size_t i = 0; i < tamanhoId; i++){
                sequencias[indiceSequencia].id[i] = linha[i + 1];
            }

            sequencias[indiceSequencia].id[tamanhoId] = '\0';

            indiceSequencia++;
            posicao = 0;

            }else{
                for(size_t i = 0; linha[i] != '\0' && linha[i] != '\n' && linha[i] != '\r'; i++){
                sequencias[indiceSequencia - 1].sequencia[posicao] = linha[i];
                posicao++;
                }
            }
        }
        for(size_t i = 0; i < qtdSequencias; i++){
            sequencias[i].sequencia[sequencias[i].qtdAmin] = '\0';
        }

        int *matrizPontuacoes = malloc(qtdSequencias * qtdSequencias * sizeof(int));
        if(matrizPontuacoes == NULL){
            fprintf(stderr, "Erro ao alocar memoria\n");

            for(size_t i = 0; i < qtdSequencias; i++){
                free(sequencias[i].id);
                free(sequencias[i].sequencia);
        }
            free(sequencias);
            fclose(arquivo);
            return EXIT_FAILURE;
        }

        for(size_t i = 0; i < qtdSequencias; i++){
            for(size_t j = i; j < qtdSequencias; j++){

                Resultado resultado = {NULL, NULL, 0};

                int sucesso = alinhar(sequencias[i].sequencia, sequencias[j].sequencia, penalidade_gap, &resultado);

                if(sucesso == 0){
                    fprintf(stderr, "Erro ao alinhar sequencias\n");

                    for(size_t x = 0; x < qtdSequencias; x++){
                        free(sequencias[x].id);
                        free(sequencias[x].sequencia);
                    }

                    free(matrizPontuacoes);
                    free(sequencias);
                    fclose(arquivo);

                    return EXIT_FAILURE;
                }
                matrizPontuacoes[i * qtdSequencias + j] = resultado.pontuacao;
                matrizPontuacoes[j * qtdSequencias + i] = resultado.pontuacao;

                free(resultado.sequencia_1);
                free(resultado.sequencia_2);
            }
        }

        printf("Matriz de pontuacoes:\n");

        for(size_t i = 0; i < qtdSequencias; i++){
            for(size_t j = 0; j < qtdSequencias; j++){
                printf("%d ", matrizPontuacoes[i * qtdSequencias + j]);
            }
            printf("\n");
        }

        for(size_t i = 0; i < qtdSequencias; i++){
            size_t indiceSemelhante;
            if(i == 0){
                indiceSemelhante = 1;
            }else{
                indiceSemelhante = 0;
            }
            for(size_t j = 0; j < qtdSequencias; j++){
                if(i == j){
                    continue;
                }
                if(matrizPontuacoes[i * qtdSequencias + indiceSemelhante] < matrizPontuacoes[i * qtdSequencias + j]){
                    indiceSemelhante = j;
                }
            }
            printf("Id da proteina: %s, Proteina semelhante: %s\n", sequencias[i].id, sequencias[indiceSemelhante].id);
        }

        for(size_t i = 0; i < qtdSequencias; i++){
                
            free(sequencias[i].id);
            free(sequencias[i].sequencia);

        }

        free(sequencias);
        free(matrizPontuacoes);

        fclose(arquivo);
        
        return EXIT_SUCCESS;
    }
