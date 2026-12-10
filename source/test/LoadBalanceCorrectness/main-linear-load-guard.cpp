/*************************************************************************
 *
 * This file is part of the SAMRAI distribution.  For full copyright
 * information, see COPYRIGHT and LICENSE.
 *
 * Copyright: (c) 1997-2026 Lawrence Livermore National Security, LLC
 * Description: Linear-load peak guard and connector transaction regression.
 *
 ************************************************************************/

#include "SAMRAI/geom/CartesianGridGeometry.h"
#include "SAMRAI/hier/BoxLevel.h"
#include "SAMRAI/hier/Connector.h"
#include "SAMRAI/hier/OverlapConnectorAlgorithm.h"
#include "SAMRAI/hier/PatchHierarchy.h"
#include "SAMRAI/hier/VariableDatabase.h"
#include "SAMRAI/mesh/CascadePartitioner.h"
#include "SAMRAI/mesh/PartitioningParams.h"
#include "SAMRAI/pdat/CellVariable.h"
#include "SAMRAI/tbox/InputDatabase.h"
#include "SAMRAI/tbox/SAMRAIManager.h"
#include "SAMRAI/tbox/TimerManager.h"

#include <cmath>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

using namespace SAMRAI;

namespace {

hier::Box
makeBox(int x, int nx, int ny, int id, int rank)
{
   const tbox::Dimension dim(2);
   hier::Index lo(dim, 0), hi(dim, 0);
   lo[0] = x;
   hi[0] = x + nx - 1;
   hi[1] = ny - 1;
   return hier::Box(lo, hi, hier::BlockId(0), hier::LocalId(id), rank);
}

double
modeledLoad(
   const hier::BoxLevel& level,
   const mesh::PartitioningParams::LoadModel& model)
{
   double sum = 0.0;
   for (hier::BoxContainer::const_iterator bi = level.getBoxes().begin();
        bi != level.getBoxes().end(); ++bi) {
      sum += model.computeBoxLoad(*bi);
   }
   return sum;
}

int
runCase(
   const std::string& name,
   int donor_width,
   double slope,
   double intercept,
   int connector_mode,
   int iterations,
   int ghost_data_id,
   int convergence_case = 0)
{
   const tbox::Dimension dim(2);
   const tbox::SAMRAI_MPI& mpi = tbox::SAMRAI_MPI::getSAMRAIWorld();
   const hier::IntVector one(dim, 1), zero(dim, 0), minimum(dim, 8);
   const hier::IntVector maximum(dim, std::numeric_limits<int>::max());
   hier::BoxContainer domain(makeBox(0, 2048, 64, 0, 0));
   const double xlo[] = {0.0, 0.0}, xhi[] = {1.0, 1.0};
   std::shared_ptr<geom::CartesianGridGeometry> geometry(
      new geom::CartesianGridGeometry(name + "Geometry", xlo, xhi, domain));
   std::shared_ptr<hier::PatchHierarchy> hierarchy(
      new hier::PatchHierarchy(name + "Hierarchy", geometry));

   hier::BoxContainer boxes;
   if (mpi.getRank() == 0 && convergence_case == 0) {
      boxes.pushBack(makeBox(0, 14, 12, 0, 0));
   }
   if (mpi.getRank() == mpi.getSize() - 1) {
      boxes.pushBack(makeBox(256, donor_width,
         convergence_case == 2 ? 8 : 32, 1, mpi.getRank()));
   }
   hier::BoxLevel balanced(boxes, one, geometry, mpi);
   const hier::BoxLevel original(balanced);
   const hier::BoxLevel reference(balanced);

   // Test no connectors, forward-owned transpose, and reverse-owned transpose.
   // The guard must preserve the original objects and ownership in both cases.
   std::unique_ptr<hier::Connector> connector_owner;
   hier::Connector* to_reference = 0;
   hier::Connector* from_reference = 0;
   if (connector_mode != 0) {
      to_reference = new hier::Connector(balanced, reference, one);
      from_reference = new hier::Connector(reference, balanced, one);
      if (connector_mode == 1) {
         connector_owner.reset(to_reference);
         to_reference->setTranspose(from_reference, true);
      } else {
         connector_owner.reset(from_reference);
         from_reference->setTranspose(to_reference, true);
      }
      hier::OverlapConnectorAlgorithm oca;
      oca.findOverlaps(*to_reference);
      oca.findOverlaps(*from_reference);
   }

   std::shared_ptr<tbox::Database> db(new tbox::InputDatabase(name + "Input"));
   db->putBool("using_linear_load", true);
   db->putDouble("linear_load_slope", slope);
   db->putDouble("linear_load_intercept", intercept);
   db->putInteger("max_linear_load_iterations", iterations);
   db->putDouble("flexible_load_tolerance", 0.05);
   db->putBool("use_vouchers", false);
   db->putBool("DEV_check_map", true);
   db->putBool("DEV_check_connectivity", true);
   db->putBool("DEV_print_steps", convergence_case != 0);
   mesh::CascadePartitioner balancer(dim, name + "Balancer", db);
   balancer.setLinearLoadPatchDataIndices(std::vector<int>(1, ghost_data_id));
   const mesh::PartitioningParams::LoadModel model =
      mesh::PartitioningParams::LoadModel::linear(
         slope, intercept, hier::IntVector(dim, 4), minimum);
   double original_local = modeledLoad(balanced, model);
   double original_max = original_local;
   if (mpi.getSize() > 1) {
      mpi.Allreduce(&original_local, &original_max, 1, MPI_DOUBLE, MPI_MAX);
   }

   // Capture the existing diagnostic to distinguish an early return from a
   // no-op whole-box correction; their final geometries can be identical.
   std::ostringstream convergence_log;
   std::streambuf* saved_log_buffer = 0;
   if (convergence_case != 0) {
      saved_log_buffer = tbox::plog.rdbuf(convergence_log.rdbuf());
   }
   balancer.loadBalanceBoxLevel(
      balanced, to_reference, hierarchy, 0, minimum, maximum,
      hierarchy->getDomainBoxLevel(), zero, one);
   if (saved_log_buffer) {
      tbox::plog.rdbuf(saved_log_buffer);
   }

   int failures = 0;
   double updated_local = modeledLoad(balanced, model);
   double updated_max = updated_local;
   if (mpi.getSize() > 1) {
      mpi.Allreduce(&updated_local, &updated_max, 1, MPI_DOUBLE, MPI_MAX);
   }
   const double tolerance =
      64.0 * std::numeric_limits<double>::epsilon() * original_max;
   if (!std::isfinite(updated_max) || updated_max > original_max + tolerance) {
      tbox::perr << name << ": modeled peak increased from " << original_max
                 << " to " << updated_max << std::endl;
      ++failures;
   }

   // Exact coverage plus cell count checks catch missing or duplicated pieces.
   const hier::BoxContainer& before =
      original.getGlobalizedVersion().getGlobalBoxes();
   const hier::BoxContainer& after =
      balanced.getGlobalizedVersion().getGlobalBoxes();
   for (hier::BoxContainer::const_iterator bi = before.begin();
        bi != before.end(); ++bi) {
      hier::BoxContainer missing(*bi);
      missing.removeIntersections(after);
      if (!missing.empty()) ++failures;
   }
   for (hier::BoxContainer::const_iterator bi = after.begin();
        bi != after.end(); ++bi) {
      hier::BoxContainer extra(*bi);
      extra.removeIntersections(before);
      if (!extra.empty()) ++failures;
   }
   if (original.getGlobalNumberOfCells() != balanced.getGlobalNumberOfCells()) {
      ++failures;
   }

   if (mpi.getSize() == 2 && donor_width == 128 && slope == 0.01 &&
       intercept == 50.0 && after.size() != before.size()) {
      // Even a planar cut raises average load above the original peak here.
      tbox::perr << name << ": harmful fragments were retained." << std::endl;
      ++failures;
   }
   if (mpi.getSize() == 2 && donor_width == 1024 &&
       updated_max >= original_max - tolerance) {
      // Whole-box moves alone cannot improve this case; useful cuts must work.
      tbox::perr << name << ": useful load reduction was lost." << std::endl;
      ++failures;
   }
   if (convergence_case != 0 && mpi.getRank() == 0) {
      const bool corrected = convergence_log.str().find(
         "linear-load peak guard: whole-box pass") != std::string::npos;
      if (convergence_case == 1 && (corrected || after.size() != 2)) {
         // With zero slope, splitting one box yields two equal-load ranks.
         // Total work doubles, but no correction is necessary.
         tbox::perr << name << ": balanced changed-total case did not exit "
                    << "after the split pass." << std::endl;
         ++failures;
      }
      if (convergence_case == 2 && (!corrected || after.size() != 1)) {
         // One minimum-size box cannot be split: total work is stable, but
         // peak/average is two.  Correction must be attempted, even if the
         // indivisible box ultimately prevents improving the imbalance.
         tbox::perr << name << ": stable-total imbalance skipped correction."
                    << std::endl;
         ++failures;
      }
   }
   if (to_reference) {
      // Both Connectors must be finalized after the guard commits or rejects
      // a trial.  Check this first: getBase()/getHead() and the overlap
      // checks below assume finalized Connectors.
      if (!to_reference->isFinalized() || !from_reference->isFinalized()) {
         tbox::perr << "FAILED " << name
                    << ": Connector not finalized after load balance."
                    << std::endl;
         return failures + 1;
      }
      if (&to_reference->getTranspose() != from_reference ||
          &from_reference->getTranspose() != to_reference ||
          &to_reference->getBase() != &balanced ||
          &from_reference->getHead() != &balanced) {
         ++failures;
      }
      failures += to_reference->checkOverlapCorrectness(false, true, true);
      failures += from_reference->checkOverlapCorrectness(false, true, true);
      failures += to_reference->checkTransposeCorrectness(*from_reference);
   }
   return failures;
}

}

int main(int argc, char* argv[])
{
   tbox::SAMRAI_MPI::init(&argc, &argv);
   tbox::SAMRAIManager::initialize();
   tbox::SAMRAIManager::startup();
   int failures = 0;
   {
      tbox::TimerManager::createManager();
      const tbox::Dimension dim(2);
      hier::VariableDatabase* vdb = hier::VariableDatabase::getDatabase();
      std::shared_ptr<pdat::CellVariable<double> > variable(
         new pdat::CellVariable<double>(dim, "GuardGhostVariable"));
      const int data_id = vdb->registerVariableAndContext(
         variable, vdb->getContext("GuardGhostContext"), hier::IntVector(dim, 4));
      for (int connector_mode = 0; connector_mode != 3; ++connector_mode) {
         for (int iterations = 1; iterations <= 3; iterations += 2) {
            const std::string suffix = std::to_string(connector_mode) + "_" +
               std::to_string(iterations);
            failures += runCase("Harmful" + suffix, 128, 0.01, 50.0,
               connector_mode, iterations, data_id);
            failures += runCase("Useful" + suffix, 1024, 0.01, 50.0,
               connector_mode, iterations, data_id);
            failures += runCase("ZeroSlope" + suffix, 128, 0.0, 50.0,
               connector_mode, iterations, data_id);
            if (tbox::SAMRAI_MPI::getSAMRAIWorld().getSize() == 2) {
               failures += runCase("BalancedChangedTotal" + suffix,
                  128, 0.0, 50.0, connector_mode, iterations, data_id, 1);
               failures += runCase("ImbalancedStableTotal" + suffix,
                  8, 0.0, 50.0, connector_mode, iterations, data_id, 2);
            }
         }
      }
      const tbox::SAMRAI_MPI& mpi = tbox::SAMRAI_MPI::getSAMRAIWorld();
      if (mpi.getSize() > 1) {
         int local_failures = failures;
         mpi.Allreduce(&local_failures, &failures, 1, MPI_INT, MPI_SUM);
      }
      if (failures == 0) {
         tbox::pout << "PASSED: linear-load peak guard" << std::endl;
      } else {
         tbox::perr << "FAILED: linear-load peak guard: " << failures << std::endl;
      }
   }
   tbox::SAMRAIManager::shutdown();
   tbox::SAMRAIManager::finalize();
   tbox::SAMRAI_MPI::finalize();
   return failures == 0 ? 0 : 1;
}
