#pragma once

namespace root_finding {

    enum class MenuChoice : int {
        kSimpleIteration = 1,
        kBisection = 2,
        kNewton = 3,
    };

    enum class ContinueChoice : int {
        kNo = 0,
        kYes = 1,
    };

    void ShowMenu();
    void RunApplication();
    void RunSimpleIteration();
    void RunBisection();
    void RunNewton();

}  // namespace root_finding
