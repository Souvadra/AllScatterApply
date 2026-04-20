#ifndef __ASAP_H
#define __ASAP_H
#include <vector>
#include <type_traits>
#include <optional>
#include "ska_sort.h"

#ifndef SORTWINSIZE
#define SORTWINSIZE          100000
#endif

#ifndef SORT
#define SORT                 1
#endif


enum MailBoxType {PUT};

// Detection idiom for Merge function
template <typename Policy, typename = void>
struct has_merge : std::false_type {};

template <typename Policy>
struct has_merge<Policy, std::void_t<
    decltype(&Policy::Merge)
>> : std::true_type {};

template <typename Policy>
inline constexpr bool has_merge_v = has_merge<Policy>::value;


template <typename KCT, typename KT, typename DT, 
          typename Policy, typename MsgT = KCT, typename AppBufT = KCT,
          size_t PktVecSize = 32 > //TODO: PktVecSize == BIGKSIZE for kmer
class ASAP {
public:
  struct msgpkt {
    MsgT keys[PktVecSize];
    int size;
  };

  class msghandler : public hclib::Selector<1, msgpkt> {
  public:
    msghandler(DT* dt): data_(dt) {
      this->mb[PUT].process = [this] (msgpkt pkt, int sender_pe) {
        this->UponRecvInternal(pkt, sender_pe);
      };
    }
    
    ~msghandler() {}
    
  private:
    DT* data_;
    
    void UponRecvInternal(msgpkt pkt, int sender_pe) {
      for (int i = 0; i < pkt.size; i++) {
        MsgT item = pkt.keys[i];
        Policy::UponRecv(data_, item);
      }
    }
  };


  std::vector<AppBufT> *appbuf;
  std::vector<msgpkt>* pktbuf;
  msghandler* selectr;

  ASAP(DT* dt, std::optional<size_t> appbuf_size = std::nullopt) {
    this->appbuf = new std::vector<AppBufT>();
    this->pktbuf = new std::vector<msgpkt>();
    this->selectr = new msghandler(dt);
    this->pktbuf->resize(TOTAL_PE);
    
    if (appbuf_size.has_value()) {
      this->appbuf->resize(appbuf_size.value());
    } else {
      this->appbuf->resize(SORTWINSIZE);
    }

    InitPkt();
  }

  ~ASAP() {
    delete appbuf;
    delete pktbuf;
    delete selectr;
  }

  void InitPkt() {
    for (int i = 0; i < TOTAL_PE; i++) {
      (*pktbuf)[i].size = 0;
    }
  }

  void EmptyPkt() {
    for (int i = 0; i < TOTAL_PE; i++) {
      if ((*pktbuf)[i].size > 0) {
        selectr->send(PUT, (*pktbuf)[i], i);
      }
      (*pktbuf)[i].size = 0;
    }
    // let the actor object know we are done communicating
    selectr->done(PUT);
  }

  void inline Add2PktBuffer(MsgT pkt) {
    int owner;
    if constexpr (std::is_same_v<MsgT, KCT>) {
      owner = Policy::owner_pe(pkt.key);
    } else {
      owner = Policy::owner_pe(pkt);
    }

    msgpkt &bigpkt = (*this->pktbuf)[owner];
    bigpkt.keys[bigpkt.size] = pkt;
    bigpkt.size++;
    
    if (bigpkt.size == PktVecSize) {
      this->selectr->send(PUT, bigpkt, owner);
      bigpkt.size = 0;
    }
  }

  void EmptyAppBuffer(uint64_t &appbuf_size) {
    if (appbuf_size == 0) return;
    
    if constexpr (!has_merge_v<Policy>){
      for (uint64_t i = 0; i < appbuf_size; i++) {
        Add2PktBuffer((*appbuf)[i]);
      }
    } else if constexpr (std::is_same_v<AppBufT, KCT>) {
      ska_sort(appbuf->begin(), appbuf->begin() + appbuf_size, 
               [](const KCT &a) { return a.key; });
      
      KCT curr = (*appbuf)[0];
      for (uint64_t i = 1; i < appbuf_size; i++) {
        KCT nxt = (*appbuf)[i];
        if (!Policy::Merge(curr, nxt)) {
          Add2PktBuffer(curr);
          curr = nxt;
        }
      }
      Add2PktBuffer(curr);
    } else {
      ska_sort(appbuf->begin(), appbuf->begin() + appbuf_size);
      
      KCT curr{(*appbuf)[0], 1};
      for (uint64_t i = 1; i < appbuf_size; i++) {
        KCT nxt{(*appbuf)[i], 1};
        if (!Policy::Merge(curr, nxt)) {
          Add2PktBuffer(curr);
          curr = nxt;
        }
      }
      
      Add2PktBuffer(curr);
    }
    appbuf_size = 0;
  }
};

#endif