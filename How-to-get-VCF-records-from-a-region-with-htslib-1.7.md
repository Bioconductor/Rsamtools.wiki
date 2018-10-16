I've been trying to figure out how to do this for days. Finally got this:
```
#include <htslib/hts.h>
#include <htslib/vcf.h>
#include <htslib/tbx.h>

static void release_resources(htsFile *fp,
                              tbx_t *idx,
                              bcf_hdr_t *hdr,
                              hts_itr_t *itr,
                              char *s,
                              bcf1_t *rec)
{
    if (rec != NULL)
        bcf_destroy(rec);
    if (s != NULL)
        free(s);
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
    assert(argc == 5);
    const char *fname = argv[1], *seq = argv[2];
    int start = atoi(argv[3]) - 1, end = atoi(argv[4]);

    htsFile *fp = NULL;
    tbx_t *idx = NULL;
    bcf_hdr_t *hdr = NULL;
    hts_itr_t *itr = NULL;
    kstring_t ksbuf = {0, 0, NULL};
    bcf1_t *rec = NULL;

    int ret = -1;

    fp = hts_open(fname, "r"); 
    if (fp == NULL) goto exit;

    idx = tbx_index_load(fname);
    if (idx == NULL) {
        printf("error: no index found for %s\n", fname);
        goto exit;
    }

    hdr = bcf_hdr_read(fp);
    if (hdr == NULL) {
        printf("error: header error in %s\n", fname);
        goto exit;
    }

    int tid = tbx_name2id(idx, seq);
    if (tid == -1) {
        printf("error: sequence %s not present in file %s\n", seq, fname);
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
    release_resources(fp, idx, hdr, itr, ksbuf.s, rec);
    return ret;
}
```
Compile with:
```
gcc -Wall -I/path/to/R/library/Rhtslib/include test_vcf_iterator.c /path/to/R/library/Rhtslib/usrlib/libhts.a -lz -lbz2 -llzma -lpthread -o test_vcf_iterator
```
Then, using `chr7-sub.vcf.gz` from the VariantAnnotation package (and after creating `.csi` index with `bcftools index chr7-sub.vcf.gz`):
```
hpages@spectre:~/sandbox$ ./test_vcf_iterator chr7-sub.vcf.gz 7 1 55000723
7	55000001	.	A	<CGA_CNVWIN>	.	.	CGA_WINEND=55002000;NS=2	CGA_CL:CGA_CP:CGA_CT:CGA_GP:CGA_LAF:CGA_LLAF:CGA_LS:CGA_PS:CGA_SCL:CGA_SLS:CGA_TS:CGA_ULAF:GT	0.998:2:=:0.773:.:.:191:62:.:0:62:.:.	1.906:4:+:1.126:0.47:0.41:196:48:1.906:196:71:0.5:.
7	55000723	.	ACATATACATACATACATACAT	.	.	.	NS=2	GT:PS	0/0:0	./.:0
```
This produces the same output as `bcftools view -Hr 7:1-55000723 chr7-sub.vcf.gz`.