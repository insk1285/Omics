import { redirect } from "next/navigation";
import { currentUser } from "@/lib/auth";
import NewJob from "./new-job";

export default async function Page() {
  const user = await currentUser();
  if (!user) redirect("/");
  return <NewJob user={user} />;
}
