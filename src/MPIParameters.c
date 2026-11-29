// Copyright (C) 2026 Junichi Baba
// SPDX-License-Identifier: GPL-3.0-or-later

#include "config.h"
#include "MPIParameters.h"

static int numprocs,myid,namelen,numgrapes,numprocspower;
#ifdef USE_MPI
static char processor_name[MPI_MAX_PROCESSOR_NAME];
#else
static char processor_name[100];
#endif

void InitializeMPIParameters(int *argc, char **argv){

#ifdef USE_MPI
    int initialized;
    MPI_Initialized(&initialized);
    if(!initialized)
        MPI_Init(argc,&argv);
    MPI_Comm_size(MPI_COMM_WORLD,&numprocs);
    MPI_Comm_rank(MPI_COMM_WORLD,&myid);
    MPI_Get_processor_name(processor_name,&namelen);

    MPISetNumProcsPower(numprocs);
    MPISetNumGrapes(MIN(numprocs,4));
#endif

    return ;
}


void MPISetMyID(int current_id){
    myid = current_id;
    return;
}

void MPISetNumProcs(int current_numprocs){
    numprocs = current_numprocs;
    return;
}

void MPISetNumGrapes(int current_numgrapes){
    numgrapes = current_numgrapes;
    return;
}

void MPISetNameLen(int current_namelen){
    namelen = current_namelen;
    return;
}

void MPISetProcessorName(char *current_processor_name){
    size_t len = MIN(strlen(current_processor_name),sizeof processor_name-1);
    memmove(processor_name,current_processor_name,len);
    processor_name[len] = '\0';
}

void MPISetNumProcsPower(int current_numprocs){
    numprocspower = 0;
    if(current_numprocs<=0 || (current_numprocs & (current_numprocs-1))!=0)
        return;
    for(; current_numprocs>1; current_numprocs/=2)
        numprocspower++;
}

int MPIGetMyID(void){
    return myid;
}

int MPIGetNumProcs(void){
    return numprocs;
}

int MPIGetNumGrapes(void){
    return numgrapes;
}

int MPIGetNameLen(void){
    return namelen;
}

char *MPIGetProcessorName(void){
    return processor_name;
}

int MPIGetNumProcsPower(void){
    return numprocspower;
}
