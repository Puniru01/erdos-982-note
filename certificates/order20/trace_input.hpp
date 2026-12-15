// The Python driver handles decompression. Read the resulting binary stream.
#pragma once
#include <cstdio>
#include <cstddef>

class TraceInput {
    std::FILE* fp;
    unsigned char block[32768];
    std::size_t next=0, count=0;
public:
    TraceInput(const char* path, const char* mode) : fp(std::fopen(path,mode)) {}
    TraceInput(const TraceInput&) = delete;
    TraceInput& operator=(const TraceInput&) = delete;
    ~TraceInput() { if (fp) std::fclose(fp); }
    bool is_open() const { return fp!=nullptr; }
    int get() {
        if (next==count) {
            count=std::fread(block,1,sizeof(block),fp);
            next=0;
            if (!count) return EOF;
        }
        return block[next++];
    }
    bool eof() const { return next==count && std::feof(fp) && !std::ferror(fp); }
    bool close_ok() {
        const int status=std::fclose(fp);
        fp=nullptr;
        return status==0;
    }
};
