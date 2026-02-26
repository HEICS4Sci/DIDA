#include "athread_utils.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef __sw_64__

// 全局哈希表
static AthreadHashNode* g_hash_table[ATHREAD_HASH_TABLE_SIZE];
static int hash_table_initialized = 0;

void athread_hash_table_init(void) {
    if (hash_table_initialized) {
        return;
    }
    
    for (int i = 0; i < ATHREAD_HASH_TABLE_SIZE; i++) {
        g_hash_table[i] = NULL;
    }
    
    hash_table_initialized = 1;
    printf("[Athread] Hash table initialized (size=%d)\n", ATHREAD_HASH_TABLE_SIZE);
}

uint32_t athread_hash(const int32_t* key) {
    uint32_t hash_value = 0;
    
    for (int i = 0; i < ATHREAD_KEY_LEN; i++) {
        hash_value += key[i];
    }
    
    return hash_value % ATHREAD_HASH_TABLE_SIZE;
}

int athread_hash_table_insert(AthreadHashNode* node) {
    if (!hash_table_initialized) {
        athread_hash_table_init();
    }
    
    if (!node || !node->key || !node->fp) {
        fprintf(stderr, "Error: Invalid hash node\n");
        return -1;
    }
    
    uint32_t index = athread_hash(node->key);
    
    // 插入到链表头部
    node->next = g_hash_table[index];
    g_hash_table[index] = node;
    
    return 0;
}

AthreadHashNode* athread_hash_table_lookup(int32_t hash_value) {
    if (!hash_table_initialized) {
        fprintf(stderr, "Error: Hash table not initialized\n");
        return NULL;
    }
    
    uint32_t index = hash_value % ATHREAD_HASH_TABLE_SIZE;
    AthreadHashNode* node = g_hash_table[index];
    
    // 简化版本：直接返回第一个节点
    // 实际应用中可能需要更精确的匹配
    return node;
}

void athread_hash_table_print(void) {
    printf("[Athread] Hash table contents:\n");
    int total_entries = 0;
    
    for (int i = 0; i < ATHREAD_HASH_TABLE_SIZE; i++) {
        AthreadHashNode* node = g_hash_table[i];
        int chain_length = 0;
        
        while (node) {
            chain_length++;
            total_entries++;
            node = node->next;
        }
        
        if (chain_length > 0) {
            printf("  Bucket %d: %d entries\n", i, chain_length);
        }
    }
    
    printf("  Total entries: %d\n", total_entries);
}

#else // !__sw_64__

void athread_hash_table_init(void) {}
uint32_t athread_hash(const int32_t* key) { return 0; }
int athread_hash_table_insert(AthreadHashNode* node) { return -1; }
AthreadHashNode* athread_hash_table_lookup(int32_t hash_value) { return NULL; }
void athread_hash_table_print(void) {}

#endif // __sw_64__
