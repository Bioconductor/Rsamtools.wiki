I've been trying to figure out how to do this for days. Finally got this:

# From a VCF file

```
#include <htslib/hts.h>
#include <htslib/vcf.h>
#include <htslib/tbx.h>

static void release_resources(htsFile *fp,
                              tbx_t *idx,
                              bcf_hdr_t *hdr,
                              hts_itr_t *itr,
                              bcf1_t *rec,
                              char *s)
{
    if (s != NULL)
        free(s);
    if (rec != NULL)
        bcf_destroy(rec);
    if (itr != NULL)
        tbx_itr_destroy(itr);
    if (hdr != NULL)
        bcf_hdr_destroy(hdr);
    if (idx != NULL)
        tbx_destroy(idx);
    if (fp != NULL)
        hts_close(fp);
}

int main(int argc, char **argv)
{
    assert(argc == 6);
    const char *fn = argv[1], *fnidx = argv[2], *seq = argv[3];
    int start = atoi(argv[4]) - 1, end = atoi(argv[5]);

    fp = hts_open(fn, "r"); 
    if (fp == NULL) goto exit;

    idx = tbx_index_load2(fn, fnidx);
    if (idx == NULL) {
        printf("error: failed to open index file %s\n", fnidx);
        goto exit;
    }

    hdr = bcf_hdr_read(fp);
    if (hdr == NULL) {
        printf("error: header error in %s\n", fn);
        goto exit;
    }

    int tid = tbx_name2id(idx, seq);
    if (tid == -1) {
        printf("error: sequence %s not present in file %s\n", seq, fn);
        goto exit;
    }

    itr = tbx_itr_queryi(idx, tid, start, end);
    if (itr == NULL) {
        printf("error: tbx_itr_queryi() returned NULL\n");
        goto exit;
    }

    rec = bcf_init();
    if (NULL == rec) {
        printf("error: bcf_init() returned NULL\n");
        goto exit;
    }

    while (tbx_itr_next(fp, idx, itr, &ksbuf) >= 0) {
        printf("%s\n", ksbuf.s);
        ret = vcf_parse1(&ksbuf, hdr, rec);
        if (ret < 0) {
            printf("parse error\n");
            goto exit;
        }
    }
    ret = 0;

    exit:
    release_resources(fp, idx, hdr, itr, rec, ksbuf.s);
    return ret;
}
```
Compile with:
```
gcc -Wall -I/path/to/R/library/Rhtslib/include test_vcf_iterator.c /path/to/R/library/Rhtslib/usrlib/libhts.a -lz -lbz2 -llzma -lpthread -o test_vcf_iterator
```
Then, using `ex1.vcf.gz` from the Rsamtools package (and after creating `.csi` index with `bcftools index ex1.vcf.gz`):
```
hpages@spectre:~/sandbox$ ./test_vcf_iterator ex1.vcf.gz ex1.vcf.gz.csi seq1 1 37
seq1	36	.	N	G,X	0	.	DP=1;I16=0,0,1,0,0,0,28,784,0,0,60,3600,0,0,0,0	PL	28,3,28,0,3,28
seq1	37	.	N	T,X	0	.	DP=2;I16=0,0,2,0,0,0,55,1513,0,0,120,7200,0,0,1,1	PL	50,6,50,0,6,50
```
This produces the same output as `bcftools view -Hr seq1:1-37 ex1.vcf.gz`.

# From a BCF file

```
#include <htslib/hts.h>
#include <htslib/vcf.h>
#include <htslib/tbx.h>

static void release_resources(htsFile *fp,
                              hts_idx_t *idx,
                              bcf_hdr_t *hdr,
                              hts_itr_t *itr,
                              bcf1_t *rec,
                              char *s)
{
    if (s != NULL)
        free(s);
    if (rec != NULL)
        bcf_destroy(rec);
    if (itr != NULL)
        bcf_itr_destroy(itr);
    if (hdr != NULL)
        bcf_hdr_destroy(hdr);
    if (idx != NULL)
        hts_idx_destroy(idx);
    if (fp != NULL)
        vcf_close(fp);
}

int main(int argc, char **argv)
{
    assert(argc == 6);
    const char *fn = argv[1], *fnidx = argv[2], *seq = argv[3];
    int start = atoi(argv[4]) - 1, end = atoi(argv[5]);

    htsFile *fp = NULL;
    hts_idx_t *idx = NULL;
    bcf_hdr_t *hdr = NULL;
    hts_itr_t *itr = NULL;
    bcf1_t *rec = NULL;
    kstring_t ksbuf = {0, 0, NULL};

    int ret = -1;

    fp = bcf_open(fn, "r"); 
    if (fp == NULL) {
        printf("error: failed to open file %s\n", fn);
        goto exit;
    }

    idx = bcf_index_load2(fn, fnidx);
    if (idx == NULL) {
        printf("error: failed to open index file %s\n", fnidx);
        goto exit;
    }

    hdr = bcf_hdr_read(fp);
    if (hdr == NULL) {
        printf("error: header error in %s\n", fn);
        goto exit;
    }

    int tid = bcf_hdr_name2id(hdr, seq);
    if (tid == -1) {
        printf("error: sequence %s not present in file %s\n", seq, fn);
        goto exit;
    }

    itr = bcf_itr_queryi(idx, tid, start, end);
    if (itr == NULL) {
        printf("error: tbx_itr_queryi() returned NULL\n");
        goto exit;
    }

    rec = bcf_init();
    if (NULL == rec) {
        printf("error: bcf_init() returned NULL\n");
        goto exit;
    }

    while (bcf_itr_next(fp, itr, rec) >= 0) {
        vcf_format(hdr, rec, &ksbuf);
        printf("%s\n", ksbuf.s);
    }
    ret = 0;

    exit:
    release_resources(fp, idx, hdr, itr, rec, ksbuf.s);
    return ret;
}
```
Compile with:
```
gcc -Wall -I/path/to/R/library/Rhtslib/include test_bcf_iterator.c /path/to/R/library/Rhtslib/usrlib/libhts.a -lz -lbz2 -llzma -lpthread -o test_bcf_iterator
```
Then, using `ex1.bcf.gz` from the Rsamtools package (and after creating `.csi` index with `bcftools index ex1.bcf.gz`):
```
hpages@spectre:~/sandbox$ ./test_bcf_iterator ex1.bcf.gz ex1.bcf.gz.csi seq1 1 37
seq1	36	.	N	G,X	0	.	DP=1;I16=0,0,1,0,0,0,28,784,0,0,60,3600,0,0,0,0	PL	28,3,28,0,3,28
seq1	37	.	N	T,X	0	.	DP=2;I16=0,0,2,0,0,0,55,1513,0,0,120,7200,0,0,1,1	PL	50,6,50,0,6,50
```
This produces the same output as `bcftools view -Hr seq1:1-37 ex1.bcf.gz`.
