#ifndef PIRANHA_PKEY_VALUE_LOOKUP_H
#define PIRANHA_PKEY_VALUE_LOOKUP_H

#include "memory_tracker.h"

#include <unordered_map>
#include <vector>

namespace piranha {

    template <typename KeyType, typename ValueType>
    class PKeyValueLookup {
    private:
        struct KeyValuePair {
            const KeyType *key;
            ValueType *value;
        };

    public:
        PKeyValueLookup() {
            /* void */
        }

        ~PKeyValueLookup() {
            /* void */
        }

        int getEntryCount() const {
            return (int)m_lookupTable.size();
        }

        ValueType *lookup(const KeyType *key) const {
            int entryCount = getEntryCount();
            if (entryCount > IndexedFrom && key != nullptr) {
                // By its hash, looking only at those that share it: a library's node expanded in a few hundred
                // contexts compared each with all before it, which took half of the time an engine loads in.
                for (; m_indexed < entryCount; ++m_indexed) {
                    const KeyType *k = m_lookupTable[m_indexed].key;
                    if (k != nullptr) m_index.emplace(k->hash(), m_indexed);
                }
                const auto range = m_index.equal_range(key->hash());
                for (auto it = range.first; it != range.second; ++it) {
                    if (*m_lookupTable[it->second].key == *key) return m_lookupTable[it->second].value;
                }

                return nullptr;
            }

            for (int i = 0; i < entryCount; i++) {
                if (key == nullptr || m_lookupTable[i].key == nullptr) {
                    if (key == m_lookupTable[i].key) {
                        return m_lookupTable[i].value;
                    }
                }
                else if (*m_lookupTable[i].key == *key) {
                    return m_lookupTable[i].value;
                }
            }

            return nullptr;
        }

        ValueType *get(int index) const {
            return m_lookupTable[index].value;
        }

        template <typename T>
        ValueType *newValue(const KeyType *key) {
            ValueType *current = lookup(key);
            if (current != nullptr) return current;

            KeyValuePair kvp;
            kvp.key = key;
            kvp.value = TRACK(new T());

            m_lookupTable.push_back(kvp);

            return kvp.value;
        }

        ValueType *newValue(const KeyType *key) {
            return newValue<ValueType>(key);
        }

        void destroy() {
            for (KeyValuePair &kvp : m_lookupTable) {
                delete FTRACK(kvp.value);
            }
        }

    protected:
        std::vector<KeyValuePair> m_lookupTable;

        // The first m_indexed entries by their keys' hash, once there are more than a few.
        static constexpr int IndexedFrom = 8;
        mutable std::unordered_multimap<size_t, int> m_index;
        mutable int m_indexed = 0;
    };

} /* namespace piranha */

#endif /* PIRANHA_PKEY_VALUE_LOOKUP_H */
