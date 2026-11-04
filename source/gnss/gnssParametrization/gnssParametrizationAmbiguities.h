/***********************************************/
/**
* @file gnssParametrizationAmbiguities.h
*
* @brief Integer and float ambiguities.
* @see GnssParametrization
*
* @author Torsten Mayer-Guerr
* @date 2021-01-23
*
*/
/***********************************************/

#ifndef __GROOPS_GNSSPARAMETRIZATIONAMBIGUITIES__
#define __GROOPS_GNSSPARAMETRIZATIONAMBIGUITIES__

// Latex documentation
#ifdef DOCSTRING_GnssParametrization
static const char *docstringGnssParametrizationAmbiguities = R"(
\subsection{Ambiguities}\label{gnssParametrizationType:ambiguities}
Sets up an ambiguity parameter for each track and phase observation type.
\begin{equation}
  [L\nu a]_r^s(t) = \dots + \text{bias}[L\nu a]^s + \text{bias}[L\nu a]_r + \lambda[L\nu] N[L\nu a]_r^s
\end{equation}
As the phase observations contain a float bias at transmitter/receiver level, not all ambiguities
are resolvable to integer values. The number of resolvable ambiguities can be increased with
known phase biases read from file via \configClass{parametrization:signalBiases}{gnssParametrizationType:signalBiases}.
In this case, \configClass{estimateTransmitter/ReceiverPhaseBias}{platformSelectorType} should
not be used for the corresponding transmitters and receivers.

In case of GLONASS, the phase biases at receiver level differ between different frequency channels
(frequency division multiple access, FDMA) and for each channel an extra float phase bias is estimated.
With \config{linearGlonassBias} a linear relationship between bias and frequency channel is assumed,
which reduces the number of float bias parameters and increases the number of resolvable integer ambiguities.

The integer ambiguities can be resolved and fixed in
\configClass{GnssProcessing:processingStep:resolveAmbiguities}{gnssProcessingStepType:resolveAmbiguities}.
Resolved integer ambiguities are not estimated as unknown parameters in
\configClass{gnssProcessingStepType:estimate}{gnssProcessingStepType} anymore
and are removed from the system of normal equations.

The estimated phase biases can be written to files in
\configClass{parametrization:signalBiases}{gnssParametrizationType:signalBiases}.

The \file{parameter names}{parameterName} are
\begin{itemize}
\item \verb|<station>:phaseBias(<gnssType>)::|,
\item \verb|<prn>:phaseBias(<gnssType>)::|,
\item \verb|<station>.<prn>:ambiguity<index>of<count>(<GnssTypes>)::<track interval>|.
\end{itemize}
)";
#endif

/***********************************************/

#include "base/import.h"
#include "config/config.h"
#include "classes/platformSelector/platformSelector.h"
#include "gnss/gnss.h"
#include "gnss/gnssLambda.h"
#include "gnss/gnssReceiver.h"
#include "gnss/gnssParametrization/gnssParametrization.h"

/***** CLASS ***********************************/

/** @brief Integer and float ambiguities.
* @ingroup gnssParametrizationGroup
* @see GnssParametrization */
class GnssParametrizationAmbiguities : public GnssParametrizationBase
{
  /** @brief Phase signal biases of receivers */
  class ParameterRecv
  {
  public:
    GnssReceiverPtr       recv;
    GnssParameterIndex    index;
    /// Phase signal types without PRN
    std::vector<GnssType> types;
    /// transformation matrix from estimated biases to original biases [cycles -> m]
    Matrix                Bias;
  };

  /** @brief Phase signal biases of transmitters */
  class ParameterTrans
  {
  public:
    GnssTransmitterPtr    trans;
    GnssParameterIndex    index;
    /// Phase signal types without ATTRIBUTE
    std::vector<GnssType> types;
    /// [cycles -> m]
    Matrix                Bias;
  };

  /** @brief Phase ambiguities of a track */
  class Ambiguity : public GnssAmbiguity
  {
  public:
    /// Phase signal types (no ATTRIBUTE) of ambiguities
    std::vector<GnssType> types;
    /// Transformation matrix from phase linear combinations (in cycles) to original phases (in meters)
    Matrix                T;
    /// value of each ambiguity parameter, in cycles
    Vector                value;
    /// index in the parameter vector
    GnssParameterIndex    index;
    Vector                resolved;

    explicit Ambiguity(GnssTrack *track) : GnssAmbiguity(track) {}

    /** @brief Gets the values of a list of original ambiguities based on the estimated set of ambiguities. */
    Vector ambiguities(const std::vector<GnssType> &types) const override;
  };

  class AmbiguityInfo;

  Gnss                           *gnss;
  std::string                     name;
  PlatformSelectorPtr             selectTransmitters, selectReceivers;
  /// List of estimated transmitter phase signal biases
  std::vector<ParameterTrans*>    paraTrans;
  /// List of estimated receiver phase signal biases
  std::vector<ParameterRecv*>     paraRecv;
  /// Whether assumes a linear relationship between receiver phase bias and frequency channel for GLONASS
  Bool                            isLinearBias;

  /** @brief Get the list of pointers of ambiguities of receivers belonging to the current process. */
  std::vector<Ambiguity*> getAmbiguities() const;

public:
  GnssParametrizationAmbiguities(Config &config);
 ~GnssParametrizationAmbiguities();

  /** @brief Initializes lists of transmitter and receiver phase signal biases */
  void   init(Gnss *gnss, Parallel::CommunicatorPtr comm) override;

  /** @brief Determines the lists of phase signal bias and ambiguity parameters. */
  void   initParameter(GnssNormalEquationInfo &normalEquationInfo) override;

  void   aprioriParameter(const GnssNormalEquationInfo &normalEquationInfo, MatrixSliceRef x0) const override;
  void   designMatrix(const GnssNormalEquationInfo &normalEquationInfo, const GnssObservationEquation &eqn, GnssDesignMatrix &A) const override;
  Double ambiguityResolve(const GnssNormalEquationInfo &normalEquationInfo, MatrixDistributed &normals, std::vector<Matrix> &n, Double &lPl, UInt &obsCount,
                          const std::vector<Byte> &selectedTransmitters, const std::vector<Byte> &selectedReceivers,
                          const std::function<Vector(const_MatrixSliceRef xFloat, MatrixSliceRef W, const_MatrixSliceRef d, Vector &xInt, Double &sigma)> &searchInteger) override;
  Double updateParameter(const GnssNormalEquationInfo &normalEquationInfo, const_MatrixSliceRef x, const_MatrixSliceRef Wz) override;
};

/***********************************************/

#endif
