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

int validadorFB(const char *entrada_1, const char *entrada_2, int penalidade_gap, size_t i, size_t j, size_t *contador, size_t *contadorOtimos){
    if(i == strlen(entrada_1) && j == strlen(entrada_2)){
        *contadorOtimos = 1;
        (*contador)++;
        return 0;
    }
    if(i == strlen(entrada_1)){
        int cont = ((int)strlen(entrada_2) - (int)j) * penalidade_gap;
        *contadorOtimos = 1;
        (*contador)++;
        return cont;
    }
    if(j == strlen(entrada_2)){
        int cont = ((int)strlen(entrada_1) - (int)i) * penalidade_gap;
        *contadorOtimos = 1;
        (*contador)++;
        return cont;
    }

    size_t otimosDiagonal = 0;
    size_t otimosAcima = 0;
    size_t otimosEsquerda = 0;

    int indice1 = converteCharBLOSUM62(entrada_1[i]), indice2 = converteCharBLOSUM62(entrada_2[j]);

    int diagonal = BLOSUM62[indice1][indice2] + validadorFB(entrada_1, entrada_2, penalidade_gap, i + 1, j + 1, contador, &otimosDiagonal);
    int acima  = penalidade_gap + validadorFB(entrada_1, entrada_2, penalidade_gap, i + 1, j, contador, &otimosAcima);
    int esquerda = penalidade_gap + validadorFB(entrada_1, entrada_2, penalidade_gap, i, j + 1, contador, &otimosEsquerda);

    int maior = diagonal;

    if(acima > maior){
        maior = acima;
    }
    if(esquerda > maior){
        maior = esquerda;
    }

    *contadorOtimos = 0;

    if(diagonal == maior){
        *contadorOtimos += otimosDiagonal;
    }
    if(acima == maior){
        *contadorOtimos += otimosAcima;
    }
    if(esquerda == maior){
        *contadorOtimos += otimosEsquerda;
    }
    
    return maior;
}

int main(int argc, char **argv) {

    Resultado resultado = {NULL, NULL, 0};
    int penalidade_gap;
    size_t contador = 0;
    size_t contadorOtimos = 0;

    if (argc != 4) {
        fprintf(stderr,
                "Uso: %s SEQUENCIA1 SEQUENCIA2 PENALIDADE_GAP\n",
                argv[0]);
        return EXIT_FAILURE;
    }

    penalidade_gap = atoi(argv[3]);

    if (!alinhar(argv[1], argv[2], penalidade_gap, &resultado)) {
        fprintf(stderr, "Alinhamento ainda nao implementado.\n");
        return EXIT_FAILURE;
    }

    printf("Pontuacao: %d\n", resultado.pontuacao);
    printf("%s\n", resultado.sequencia_1);
    printf("%s\n", resultado.sequencia_2);

    // eventosAlin(&resultado);

    if(strlen(argv[1]) <= 5 && strlen(argv[2]) <= 5){
        int testeFB = validadorFB(argv[1], argv[2], penalidade_gap, 0, 0, &contador, &contadorOtimos);
        if(testeFB == resultado.pontuacao){
            printf("Validacao por força bruta: OK\n");
        }else{
            printf("Validacao por força bruta: ERRO\n");
        }
        printf("Alinhamentos examinados: %zu\n", contador);
        printf("Alinhamentos otimos: %zu\n", contadorOtimos);
    }

    free(resultado.sequencia_1);
    free(resultado.sequencia_2); 

    return EXIT_SUCCESS;
}
