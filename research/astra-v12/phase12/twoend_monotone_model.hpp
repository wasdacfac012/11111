#pragma once
#include "primal_model.hpp"
namespace astra_primal {
// Independent tightening: the original root bound and the actual-coordinate
// bound both dominate the same true event weight. Their minimum is valid
// even when the independently rounded actual bound exceeds the root cell.
struct MonotoneJointModel : JointModel {
    L arcActual(int i,int j,int s_i)const{
        auto a=JointModel::arcActual(i,j,s_i);
        return std::min(a,(*arcMatrix)(i,j));
    }
    L slotActual(int j,int t,int s_j)const{
        auto a=JointModel::slotActual(j,t,s_j);
        return std::min(a,(*slotMatrix)(j,t));
    }
};
}
