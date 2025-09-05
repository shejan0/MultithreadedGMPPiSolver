#include <stdio.h>
#include <stdlib.h>
#include <gmp.h>
#include <mpfr.h>
#include <mpf2mpfr.h>
#include <limits.h>
#include <float.h>
#include <pthread.h>
#include <string.h>
#include <stdbool.h>
#include <errno.h>
#include <time.h>
#define PRINTPROGRESS false
#define ORDER UINT_MAX
typedef struct{
    mpfr_t* add,*sub;
    unsigned long start,end;
} data;
mpfr_t *addarr,*subarr;
unsigned long threads;

void *calc(void* arg){
    data * t = (data*)arg;
    pthread_t self=pthread_self();
    bool state=false;// on false add to add, on true, add to sub
    mpfr_t curval,curdivided,one;
    mpfr_init_set_ui(one,1,MPFR_RNDN);
    unsigned long d=0;
    for(unsigned long n=t->start;n<t->end;n+=2){
        mpfr_init_set_ui(curval,n,MPFR_RNDN);
        mpfr_init_set_ui(curdivided,0,MPFR_RNDN);
        mpfr_div(curdivided,one,curval,MPFR_RNDN);
        if(!state){
            mpfr_add(*t->add,*t->add,curdivided,MPFR_RNDN);
        }else{
            mpfr_add(*t->sub,*t->sub,curdivided,MPFR_RNDN);
        }
        mpfr_clear(curval);
        mpfr_clear(curdivided);
        if(PRINTPROGRESS){
           if(d%1000==0){
                printf("Thread %lu reached loop: %lu\n",self,d);
            }
        }

        state=!state;
        d++;
    }
    mpfr_clear(one);
    free(t);
    return NULL;
}
int main(int argc, char* argv[])
{
    printf ("MPFR library: %-12s\nMPFR header:  %s (based on %d.%d.%d)\n",
          mpfr_get_version (), MPFR_VERSION_STRING, MPFR_VERSION_MAJOR,
          MPFR_VERSION_MINOR, MPFR_VERSION_PATCHLEVEL);
    if(argc<2){ //check for thread argument
        fprintf(stderr,"Insufficient arguments\n");
        fprintf(stderr,"Usage: %s <amount of threads> [<amount of precision> <location of outputfile>]\n",argv[0]);
        exit(-1);
    }
    threads=strtol(argv[1],NULL,10); //atoi but with error checking
    if(threads==LONG_MIN||threads==LONG_MAX){
        perror("Known errors for strtol");
        exit(-1);
    }
    if(argc>2){ //if the second argument is there, this is the precision value
        mpfr_set_default_prec(strtol(argv[2],NULL,10));
    }else{
        mpfr_set_default_prec((long)256);
    }
    //printf("%ld",threads);
    pthread_t tid[threads]; //make an array to store the thread IDs
    addarr=(mpfr_t*)malloc(threads*sizeof(mpfr_t)); //allocate space for addition floats
    subarr=(mpfr_t*)malloc(threads*sizeof(mpfr_t)); //allocate space for subtraction floats
    if(addarr==NULL){
        fprintf(stderr,"Failed allocation of ADD MPFR_Ts\n");
        exit(-1);
    }
    if(subarr==NULL){
        fprintf(stderr,"Failed allocation of SUB MPFR_Ts\n");
        exit(-1);
    }
    printf("Using Gregory-Leibniz Series calculation for PI between 1 and %lu\nusing %ld mantissa precision in GNU MPFR\n",ORDER,mpfr_get_default_prec());

    for(long n=0;n<threads;n++){ //initialize MPFR structures
        mpfr_init_set_d(addarr[n],0,MPFR_RNDN); //set to zero and round nearest
        mpfr_init_set_d(subarr[n],0,MPFR_RNDN); //set to zero and round nearest
    }

    /*int d=0;
    for(unsigned long n=1;n<ULONG_MAX;n+=(ULONG_MAX/threads)-1){
        data *t = (data*)malloc(sizeof(data));
        if(t==NULL){
            fprintf(stderr,"Failed allocation of DATA %d\n",d);
            exit(-1);
        }
        t->point=&arr[d];
        t->start=n;
        t->end=n+(ULONG_MAX/threads);
        printf("Starting thread %d\n",d);
        if(pthread_create(&tid[d],NULL,calc,t)!=0){
            fprintf(stderr,"Unable to start THREAD %d\n",d);
            exit(-1);
        }
        d++;
    }*/
    unsigned long frac=ORDER/threads; //the fractional of each section
    printf("Each thread has a fraction of %lu and %lu operations to complete\n",frac,frac/2);
    clock_t starttime=clock(),endtime;
    for(unsigned long n=0;n<threads;n++){
        data *t = (data*)malloc(sizeof(data)); //passed as argument to each thread
        if(t==NULL){
            fprintf(stderr,"Failed allocation of DATA %lu\n",n);
            exit(-1);
        }
        t->add=&addarr[n]; //pass a pointer to each thread's MPFR structures for their addition and subtraction points
        t->sub=&subarr[n];
        t->start=n*frac+1;
        t->end=(n+1)*frac+1;
        if(pthread_create(&tid[n],NULL,calc,t)!=0){
            fprintf(stderr,"Unable to start THREAD %lu\n",n);
            exit(-1); //kill whole program
        }
        printf("Started thread %lu, ID: %lu\n",n,tid[n]);
    }
    for(unsigned long n=0;n<threads;n++){
        pthread_join(tid[n],NULL); //wait on threads on main thread
        printf("Thread %lu finished\n",n);
    }
    endtime=clock();
    FILE * f,*fpiff;
    bool fpif=false;
    if(argc>3){ //if there are 3 arguments
        fpif=true;
        char fpifs[100];
        strcpy(fpifs,argv[3]);
        strcat(fpifs,"fpif");
        f=fopen(argv[3],"w"); //open file on disk for raw
        fpiff=fopen(fpifs,"wb");
    }else{
        fpif=false;
        f=stdout; //just print to terminal
    }
    printf("Calculating\n");
    mpfr_t finished,finished4;
    mpfr_init_set_d(finished,0,MPFR_RNDN);
    for(unsigned long n=0;n<threads;n++){
        mpfr_add(finished,finished,addarr[n],MPFR_RNDN);
        mpfr_sub(finished,finished,subarr[n],MPFR_RNDN);
    }
    mpfr_init_set(finished4,finished,MPFR_RNDN);
    printf("Printing\n");
    fprintf(f,"Final runtime: %ld seconds\n",(endtime-starttime)/CLOCKS_PER_SEC);
    fprintf(f,"Final pi/4 value is: ");
    mpfr_out_str(f,10,0,finished,MPFR_RNDN);
    fprintf(f,"\n");
    mpfr_mul_ui(finished4,finished,4,MPFR_RNDN);
    fprintf(f,"Final pi value is: ");
    mpfr_out_str(f,10,0,finished4,MPFR_RNDN);
    fprintf(f,"\n");
    if(fpif){
        fprintf(fpiff,"pi/4\n");
        mpfr_fpif_export(fpiff,finished);
        fprintf(fpiff,"\n");
        //long d =0;
        /*for(int n=0;n<8;n++){
            fwrite(&d,sizeof(long),1,fpiff);
        }*/
        fprintf(fpiff,"\n");
        fprintf(fpiff,"pi\n");
        mpfr_fpif_export(fpiff,finished4);
    }
    mpfr_clear(finished);
    mpfr_clear(finished4);
    for(unsigned long n=0;n<threads;n++){
        mpfr_clear(addarr[n]);
        mpfr_clear(subarr[n]);
    }
    free(addarr);
    free(subarr);

}
