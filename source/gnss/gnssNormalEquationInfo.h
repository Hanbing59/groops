/***********************************************/
/**
* @file gnssNormalEquationInfo.h
*
* @brief GNSS normal equations.
*
* @author Torsten Mayer-Guerr
* @date 2010-08-03
*
*/
/***********************************************/

#ifndef __GROOPS_GNSSNORMALEQUATIONINFO__
#define __GROOPS_GNSSNORMALEQUATIONINFO__

#include <regex>
#include "parallel/parallel.h"
#include "parallel/matrixDistributed.h"
#include "base/parameterName.h"

/** @addtogroup gnssGroup */
/// @{

/***** CLASS ***********************************/

/** @brief Index of a GNSS parameter in the normal equation info. */
class GnssParameterIndex
{
  /// Index of the parameter in the normal equation info
  UInt index;
public:
  /** @brief Constructor */
  GnssParameterIndex(UInt idx=NULLINDEX) : index(idx) {}

  /** @brief Checks if the index is valid */
  explicit operator bool() const {return index != NULLINDEX;}

  friend class GnssNormalEquationInfo;
  friend class GnssDesignMatrix;
};

/***** CLASS ***********************************/

/** @brief GNSS normal equation information */
class GnssNormalEquationInfo
{
public:
  Parallel::CommunicatorPtr comm;
  /// wildcard matching, enable/disable
  std::vector<std::pair<std::regex, Bool>> enableParametrizations;
  /// Whether building the normal equation for each receiver separately
  Bool                      isEachReceiverSeparately;
  /// Whether each receiver has estimated parameters
  std::vector<Byte>         estimateReceiver;
  /// epochs to estimate
  std::vector<UInt>         idEpochs;
  /// Default block size for epoch-dependent non-ambiguity parameters
  UInt                      defaultBlockSizeEpoch;
  /// Default block size for epoch-independent interval parameters
  UInt                      defaultBlockSizeInterval;
  /// Default block size for ambiguity parameters
  UInt                      defaultBlockSizeAmbiguity;
  /// Default number of receivers per block
  UInt                      defaultBlockReceiverCount;
  UInt                      defaultBlockCountReduction;
  /// Whether to keep epoch normals in memory
  Bool                      keepEpochNormalsInMemory;
  /// Whether to accumulate epoch observations
  Bool                      accumulateEpochObservations;

  /**
   * @brief Constructor for GnssNormalEquationInfo
   * @param countEpoch Number of epochs
   * @param countReceiver Number of receivers
   * @param countTransmitter Number of transmitters (Not used)
   * @param comm Parallel communicator
   */
  GnssNormalEquationInfo(UInt countEpoch, UInt countReceiver, UInt countTransmitter, Parallel::CommunicatorPtr comm);

  /** @brief Initializes the list of parameter names and index */
  void initNewParameterNames();

  /** @brief Adds epoch-dependent receiver parameters */
  GnssParameterIndex parameterNamesEpochReceiver   (UInt idEpoch, UInt idRecv,  const std::vector<ParameterName> &parameterNames)              {return addParameters(idEpoch,   idRecv,    NULLINDEX, parameterNames);}
  /** @brief Adds epoch-dependent transmitter parameters */
  GnssParameterIndex parameterNamesEpochTransmitter(UInt idEpoch, UInt idTrans, const std::vector<ParameterName> &parameterNames)              {return addParameters(idEpoch,   NULLINDEX, idTrans,   parameterNames);}
  /** @brief Adds epoch-dependent other parameters */
  GnssParameterIndex parameterNamesEpochOther      (UInt idEpoch, const std::vector<ParameterName> &parameterNames)                            {return addParameters(idEpoch,   NULLINDEX, NULLINDEX, parameterNames);}
  /** @brief Adds epoch-independent receiver parameters */
  GnssParameterIndex parameterNamesReceiver        (UInt idRecv,  const std::vector<ParameterName> &parameterNames)                            {return addParameters(NULLINDEX, idRecv,    NULLINDEX, parameterNames);}
  /** @brief Adds epoch-independent transmitter parameters */
  GnssParameterIndex parameterNamesTransmitter     (UInt idTrans, const std::vector<ParameterName> &parameterNames)                            {return addParameters(NULLINDEX, NULLINDEX, idTrans,   parameterNames);}
  /** @brief Adds epoch-independent other parameters */
  GnssParameterIndex parameterNamesOther           (const std::vector<ParameterName> &parameterNames)                                          {return addParameters(NULLINDEX, NULLINDEX, NULLINDEX, parameterNames);}
  /** @brief Adds ambiguity parameters */
  GnssParameterIndex parameterNamesAmbiguity       (UInt idEpoch, UInt idRecv, UInt idTrans, const std::vector<ParameterName> &parameterNames) {return addParameters(idEpoch,   idRecv,    idTrans,   parameterNames);}

  /**
   * @brief Calculates the indexes and arranges the layout of all GNSS parameters
   * @param recvProcess Vector containing the process ID of each receiver
   */
  void calculateIndex(const Vector &recvProcess);

  /** @brief Returns the index of the block which the given parameter specified by its index belongs to */
  UInt block(const GnssParameterIndex &index) const {return block_.at(index.index);}

  /** @brief Returns the start index of the block which the given parameter specified by its index belongs to */
  UInt index(const GnssParameterIndex &index) const {return index_.at(index.index);}

  /** @brief Returns the number of associated parameters of the given parameter specified by its index */
  UInt count(const GnssParameterIndex &index) const {return count_.at(index.index);}

  /** @brief Returns the list of parameter names of all associated parameters from all GNSS parameters */
  const std::vector<ParameterName> &parameterNames() const {return parameterNames_;}

  /** @brief Returns the list of all block indices */
  const std::vector<UInt>          &blockIndices()   const {return blockIndices_;}

  /** @brief Returns the total number of parameters, i.e. the dimension of the distributed matrix */
  UInt parameterCount()   const {return blockIndices_.back();}

  /** @brief Returns the start index of a given block */
  UInt blockIndex(UInt i) const {return blockIndices_.at(i);}

  /** @brief Returns the size of a given block */
  UInt blockSize(UInt i)  const {return blockIndices_.at(i+1)-blockIndices_.at(i);}

  /** @brief Returns the number of blocks */
  UInt blockCount()       const {return blockIndices_.size()-1;}

  /** @brief Returns the number of blocks of a given epoch */
  UInt blockCountEpoch(UInt idEpoch) const {return blockCountEpoch_.at(idEpoch);}

  /** @brief Returns the start block index of epoch-independent interval parameters */
  UInt blockInterval()  const {return blockInterval_;}

  /** @brief Returns the start block index of ambiguity parameters */
  UInt blockAmbiguity() const {return blockAmbiguity_;}

  /**
   * @brief Returns the rank of a given block
   * @param i Used to calculate the row index in the process grid
   * @param k Used to calculate the column index in the process grid
   * @param commSize Number of processes in the communicator
   * @return The rank of the specified block
   */
  UInt normalsBlockRank(UInt i, UInt k, UInt commSize);

private:
  /** @brief A GNSS parameter */
  class Parameter
  {
  public:
    /// Epoch index of this epoch-dependent parameter
    UInt idEpoch;
    /// Receiver index of this receiver-specific parameter
    UInt idRecv;
    /// Transmitter index of this transmitter-specific parameter
    UInt idTrans;
    /// Rank of this parameter
    UInt rank;
    /// Index of this parameter in the global list of parameters
    UInt idx;
    /// List of parameter names associated with this parameter
    std::vector<ParameterName> names;
  };

  /// List of all GNSS parameters, only used internally for sorting and indexing parameters
  std::list<Parameter>       parameters;
  /// Index of the block which each parameter belongs to
  std::vector<UInt>          block_;
  /// Start index of the block which each parameter belongs to
  std::vector<UInt>          index_;
  /// Number of associated parameters of each parameter
  std::vector<UInt>          count_;
  /// List of parameter names of all associated parameters from all GNSS parameters
  std::vector<ParameterName> parameterNames_;
  /// Start index of each block while the last element indicates the end of the last block
  std::vector<UInt>          blockIndices_;
  /// Rank of each block
  std::vector<UInt>          blockRank_;
  /// Number of blocks of each epoch
  std::vector<UInt>          blockCountEpoch_;
  /// Start block index of epoch-independent interval parameters
  UInt                       blockInterval_;
  /// Start block index of ambiguity parameters
  UInt                       blockAmbiguity_;

  /**
   * @brief Adds a GNSS parameter to the list of GNSS parameters
   * @param idEpoch The epoch index
   * @param idRecv The receiver index
   * @param idTrans The transmitter index
   * @param parameterNames The list of parameter names
   * @return The index of the added GNSS parameter in the global list of parameters
   */
  GnssParameterIndex addParameters(UInt idEpoch, UInt idRecv, UInt idTrans, const std::vector<ParameterName> &parameterNames);
};

/// @}

/***********************************************/

#endif
