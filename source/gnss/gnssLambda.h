/***********************************************/
/**
* @file gnssLambda.h
*
* @brief LAMBDA - Least-squares AMBiguity Decorrelation Adjustment.
*
* @author Torsten Mayer-Guerr
* @date 2013-06-24
*
*/
/***********************************************/

#ifndef __GROOPS_GNSSLAMBDA__
#define __GROOPS_GNSSLAMBDA__

/***********************************************/

#include <map>
#include "base/import.h"
#include "base/gnssType.h"

/***** CLASS ***********************************/

/** @brief LAMBDA - Least-squares AMBiguity Decorrelation Adjustment.
* @ingroup gnssGroup */
namespace GnssLambda
{
  /** @brief Sparse transformation matrix.
  * In both directions: direct and back.
  * Created by elementary transformations (swap and reduce) */
  class Transformation
  {
    /** @brief Forward (direct) transformation matrix. Each element of the vector
     * represents a linear combination of rows of the input matrix which makes
     * the corresponding row of the newly constructed matrix. In other words,
     * the i-th vector specifies the linear combination of rows of the input
     * matrix which makes the i-th row of the newly constructed matrix.
     * Each key-value pair of the map corresponds to one term in the linear
     * combination of which the key means the row index of the input matrix,
     * and the value is the factor (coefficient) to be multiplied by that row.
     */
    std::vector<std::map<UInt, Double>> columnForward;
    /** @brief Backward (inverse) transformation matrix. Each element of the vector
     * represents a set of contributions to the newly constructed matrix from
     * the corresponding row of the input matrix. In other words, the i-th
     * vector specifies the set of contributions from the i-th row of the input
     * matrix to the newly constructed matrix. Each key-value pair of the map
     * corresponds to one term of this contribution set, where the key
     * represents the row index of the newly constructed matrix which receives
     * this contribution, and the value is the factor (coefficient) to be
     * multiplied by the row of the input matrix.
     */
    std::vector<std::map<UInt, Double>> columnBackward;

  public:
    Transformation(UInt dim=0);
   ~Transformation() {}

    /**
     * @brief Reduces row @p k by subtracting @p alpha times row @p i, i.e. row(k) -= alpha * row(i).
     * @param alpha The factor to multiply row @p i by before subtracting.
     * @param i The index of the row to be multiplied and subtracted.
     * @param k The index of the row to be reduced.
     */
    void reduce(Double alpha, UInt i, UInt k);

    /** @brief Swaps the two rows @p i and @p k of the forward and backward transformation matrix. */
    void swap(UInt i, UInt k);

    /**
     * @brief Applies the forward transformation to the input matrix.
     * @param x The input matrix to be transformed.
     * @return The transformed matrix.
     */
    Matrix transform(const_MatrixSliceRef x) const;
    /**
     * @brief Applies the backward transformation to the input matrix.
     * @param x The input matrix to be transformed back.
     * @return The transformed matrix.
     */
    Matrix transformBack(const_MatrixSliceRef x)  const;
    Matrix distributeBack(const_MatrixSliceRef x) const;
  };

  // ======================

  enum class IncompleteAction {STOP, SHRINKBLOCKSIZE, IGNORE, EXCEPTION};

  /**
   * @brief Determines automatically the phase linear combinations using the LAMBDA method.
   * @param types List of phase observations types.
   * @param wavelengthFactor Wavelength factor for old receivers using squaring technology.
   * @param weightRange Weight of range observation (relative to phase observation), used as
   *        a constraint for the range parameter in the design matrix.
   * @return The transformation matrix from phase linear combinations (in cycles) to
   * original phases (in meters) which is square matrix with dimensions equal to the number
   * of phase types.
   */
  Matrix phaseDecorrelation(const std::vector<GnssType> &types, Double wavelengthFactor, Double weightRange=0.0);

  // LAMBDA method
  UInt   choleskyPivot(Bool reverse, Matrix &N, Transformation &Z, UInt index0Z, Double tolerance, Bool timing);
  Bool   choleskyReduce(UInt i, UInt k, MatrixSliceRef W, Transformation &transformation);
  Vector choleskyTransform(MatrixSliceRef W, Transformation &transformation, Bool timing);
  Bool   searchInteger(const_MatrixSliceRef xFloat, MatrixSliceRef W, const_MatrixSliceRef d, UInt maxSearchSteps, Vector &solution, Double &minNorm);
  Vector searchIntegerBlocked(const_MatrixSliceRef xFloat, MatrixSliceRef W, const_MatrixSliceRef d,
                              Double sigmaMaxResolve, UInt searchBlockSize, UInt maxSearchSteps, IncompleteAction incompleteAction, Bool timing,
                              Vector &isNotFixed, Double &sigma, Matrix &solutionSteps);
}

/***********************************************/

#endif /* __GROOPS___ */
